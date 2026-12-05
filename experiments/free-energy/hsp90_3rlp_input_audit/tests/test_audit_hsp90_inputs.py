"""Two-sided unit tests for hsp90_3rlp_input_audit."""

from __future__ import annotations

import csv
import math
from pathlib import Path
import sys
import zipfile

import networkx as nx
import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

EXP_DIR = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = EXP_DIR / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import audit_hsp90_inputs as audit
import build_and_verify_zip as zip_audit


def _make_3d_test_mol(name: str = "phenol_3d_test") -> tuple[Chem.Mol, str]:
    mol = Chem.AddHs(Chem.MolFromSmiles("Oc1cc(O)ccc1C(C)(C)O"))
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
    mol.SetProp("_Name", name)
    sdf_block = Chem.MolToMolBlock(mol) + "\n$$$$\n"
    return mol, sdf_block


def test_audit_single_ligand_two_sided() -> None:
    mol, blk = _make_3d_test_mol()
    pos = np.asarray(mol.GetConformer().GetPositions(), dtype=np.float64)
    # Place receptor and crystal water far away -> clean pass
    rec_xyz = pos + np.array([10.0, 0.0, 0.0])
    wat_xyz = pos + np.array([0.0, 10.0, 0.0])

    good = audit.audit_single_ligand(
        mol, blk, rec_xyz, wat_xyz, wat_xyz, applied_shift_a=3.5
    )
    assert good["n_atoms_sdf_block"] == good["n_heavy_rdkit"] == 12
    assert good["ligand_coords_valid"] == 1
    assert good["charge_neutral"] == 1
    assert good["n_phenolic_oh"] == 2
    assert math.isclose(good["recovered_shift_A"], 3.5, abs_tol=1e-6)

    # Planted protein clash (< 1.5 A) -> must fail closed
    rec_clash = pos.copy()
    rec_clash[:, 0] += 0.5
    bad_prot = audit.audit_single_ligand(mol, blk, rec_clash, wat_xyz, wat_xyz)
    assert bad_prot["no_protein_clash_1p5A"] == 0
    assert bad_prot["ligand_coords_valid"] == 0

    # Planted planar ligand (z = 0) -> must fail closed
    mol_flat = Chem.Mol(mol)
    conf = mol_flat.GetConformer()
    for i in range(mol_flat.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        conf.SetAtomPosition(i, (float(p.x), float(p.y), 0.0))
    bad_flat = audit.audit_single_ligand(mol_flat, blk, rec_xyz, wat_xyz, wat_xyz)
    assert bad_flat["has_3d_coords"] == 0
    assert bad_flat["ligand_coords_valid"] == 0


def test_audit_edge_cycle_and_policy_two_sided() -> None:
    g = nx.Graph()
    g.add_edges_from([("A", "B"), ("B", "C"), ("C", "A"), ("C", "D")])
    bridges = {tuple(sorted(e)) for e in nx.bridges(g)}
    assert tuple(sorted(("C", "D"))) in bridges
    assert tuple(sorted(("A", "B"))) not in bridges

    cyc_edge = audit.audit_edge_record(
        edge_id="A_to_B", ligand_a="A", ligand_b="B", regime="intact_structural",
        is_connected=True, in_cycle=True, n_cycles=1, chg_diff=0,
        n_heavy_a=20, n_heavy_b=21, n_mapped_heavy=19,
        allow_ring_breaking=1, assigned_windows=22,
    )
    assert cyc_edge["edge_audit_ok"] == 1
    assert cyc_edge["in_cycle"] == 1

    # Wrong window count for ring-breaking -> fails closed
    bad_win = audit.audit_edge_record(
        edge_id="A_to_B", ligand_a="A", ligand_b="B", regime="labile",
        is_connected=True, in_cycle=True, n_cycles=1, chg_diff=0,
        n_heavy_a=20, n_heavy_b=21, n_mapped_heavy=19,
        allow_ring_breaking=1, assigned_windows=11,
    )
    assert bad_win["window_policy_ok"] == 0
    assert bad_win["edge_audit_ok"] == 0

    # Non-zero charge diff without correction -> fails closed
    bad_chg = audit.audit_edge_record(
        edge_id="A_to_B", ligand_a="A+", ligand_b="B", regime="labile",
        is_connected=True, in_cycle=True, n_cycles=1, chg_diff=-1,
        n_heavy_a=20, n_heavy_b=21, n_mapped_heavy=19,
        allow_ring_breaking=0, assigned_windows=11,
    )
    assert bad_chg["chg_diff_zero"] == 0
    assert bad_chg["edge_audit_ok"] == 0


def test_audit_prmtop_readback(tmp_path: Path) -> None:
    # Build minimal Amber prmtop snippet with HID, HIE, WAT and neutral charge (18.2223 scale)
    prmtop = tmp_path / "test.prmtop"
    q_amber = 0.5 * audit.AMBER_CHARGE_SCALE
    prmtop.write_text(
        "%VERSION  VERSION_STAMP = V0001.000\n"
        "%FLAG CHARGE\n"
        "%FORMAT(5E16.8)\n"
        f"{q_amber:16.8E}{-q_amber:16.8E}\n"
        "%FLAG RESIDUE_LABEL\n"
        "%FORMAT(20a4)\n"
        "HID HIE WAT \n",
        encoding="utf-8",
    )
    res = audit.audit_prmtop(prmtop)
    assert res["protonation_counts"]["HID"] == 1
    assert res["protonation_counts"]["HIE"] == 1
    assert res["protonation_counts"]["HIS"] == 0
    assert res["n_wat"] == 1
    assert abs(res["net_charge_e"]) < 1e-6


def test_audit_pdb_quality_detects_altloc_and_break(tmp_path: Path) -> None:
    pdb_good = tmp_path / "good.pdb"
    pdb_good.write_text(
        "ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N\n"
        "ATOM      2  CA  GLY A   1       1.450   0.000   0.000  1.00 10.00           C\n"
        "ATOM      3  C   GLY A   1       2.000   1.400   0.000  1.00 10.00           C\n"
        "ATOM      4  O   GLY A   1       1.300   2.400   0.000  1.00 10.00           O\n"
        "ATOM      5  N   GLY A   2       3.300   1.500   0.000  1.00 10.00           N\n"
        "ATOM      6  CA  GLY A   2       4.000   2.800   0.000  1.00 10.00           C\n"
        "ATOM      7  C   GLY A   2       5.500   2.800   0.000  1.00 10.00           C\n"
        "ATOM      8  O   GLY A   2       6.100   1.700   0.000  1.00 10.00           O\n",
        encoding="utf-8",
    )
    good = audit.audit_pdb_quality(pdb_good)
    assert good["n_altlocs"] == 0
    assert good["n_chain_breaks"] == 0
    assert good["n_missing_heavy_residues"] == 0

    pdb_bad = tmp_path / "bad.pdb"
    pdb_bad.write_text(
        "ATOM      1  CA AGLX A   1       0.000   0.000   0.000  0.50 10.00           C\n"
        "ATOM      2  CA  GLY A   1       0.000   0.000   0.000  1.00 10.00           C\n"
        "ATOM      3  CA  GLY A   5      12.000   0.000   0.000  1.00 10.00           C\n",
        encoding="utf-8",
    )
    bad = audit.audit_pdb_quality(pdb_bad)
    assert bad["n_altlocs"] == 1
    assert bad["n_chain_breaks"] == 1
    assert bad["n_missing_heavy_residues"] == 2


def test_planted_failing_twins_all_refused() -> None:
    mol, blk = _make_3d_test_mol()
    pos = np.asarray(mol.GetConformer().GetPositions(), dtype=np.float64)
    rec_xyz = pos + np.array([10.0, 0.0, 0.0])
    wat_xyz = pos + np.array([0.0, 10.0, 0.0])
    twins = audit.run_planted_failing_twins(
        base_mol=mol,
        base_sdf_block=blk,
        receptor_heavy_xyz=rec_xyz,
        restored_water_xyz=wat_xyz,
        all_water_xyz=wat_xyz,
    )
    assert len(twins) == 10
    assert sum(t["passed_audit"] for t in twins) == 0
    assert sum(t["refused"] for t in twins) == 10


def test_parse_bestpractices_output() -> None:
    sample = (
        "==============================================================================\n"
        "alchemical — Best Practices\n"
        "https://example.org\n"
        "==============================================================================\n"
        " [  ok  ] must     alch-01    Question one?\n"
        "            -> detail one\n"
        "            §1\n"
        " [ FAIL ] should   alch-05    Question two?\n"
        "            -> detail two\n"
        "            §2\n"
    )
    rows = audit.parse_bestpractices_output(sample)
    assert len(rows) == 2
    assert rows[0]["paper"] == "alchemical"
    assert rows[0]["is_must_pass"] == 1
    assert rows[1]["status"] == "FAIL"
    assert rows[1]["is_must_pass"] == 0


def test_zip_bundle_verification_two_sided(tmp_path: Path) -> None:
    staging = tmp_path / "staging"
    sample_members = [
        "README.md",
        "01_paper_figures_and_pdf/F1_workflow.png",
        "01_paper_figures_and_pdf/ED1_extra.png",
        "02_slide_deck_pngs_and_pptx/slide-01.png",
        "03_all_experiment_figures/experiments/free-energy/exp1/figures/a.png",
        "03_all_experiment_figures/experiments/gcmc-miel/exp2/figures/b.png",
        "03_all_experiment_figures/experiments/water-network/exp3/figures/c.png",
        "03_all_experiment_figures/experiments/corpus/exp4/figures/d.png",
        "03_all_experiment_figures/thira_hsp90_3rlp_stage1_runs_slice/crystal_retained/e.png",
        "04_large_run_3rlp_inputs/receptors/protein.pdb",
        "04_large_run_3rlp_inputs/prepared_complexes/prep/cmpd_9/a.pdb",
        "04_large_run_3rlp_inputs/configs_and_manifests/openfe_full_settings.yaml",
    ]
    for rel in sample_members:
        p = staging / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(f"payload:{rel}\n".encode("utf-8"))

    zip_path = tmp_path / "out" / "bundle.zip"
    manifest_path = tmp_path / "out" / "bundle.MANIFEST.tsv"
    sha_path = tmp_path / "out" / "bundle.sha256"
    data_dir = tmp_path / "data"

    summary = zip_audit.build_and_verify_inspection_bundle(
        staging_dir=staging,
        zip_path=zip_path,
        manifest_path=manifest_path,
        sha256_path=sha_path,
        out_data_dir=data_dir,
    )

    assert summary["n_groups"] == 11
    assert summary["groups_passed"] == 11
    assert summary["planted_passed"] == 0
    assert summary["planted_total"] == 8
    assert zip_path.is_file()
    assert manifest_path.is_file()
    assert sha_path.is_file()

    with (data_dir / "zip_bundle_audit.csv").open("r", encoding="utf-8") as fh:
        bundle_rows = list(csv.DictReader(fh))
    assert len(bundle_rows) == 11
    assert all(r["all_members_crc_and_sha256_ok"] == "1" for r in bundle_rows)

    with (data_dir / "zip_planted_corruptions.csv").open("r", encoding="utf-8") as fh:
        planted_rows = list(csv.DictReader(fh))
    assert len(planted_rows) == 8
    assert all(r["passed_zip_audit"] == "0" and r["refused"] == "1" for r in planted_rows)

    # Corrupting a copy of the built zip must fail verify_zip_archive
    expected = {
        rel: ((staging / rel).stat().st_size, zip_audit.sha256_file(staging / rel))
        for rel in sample_members
    }
    bad_copy = tmp_path / "out" / "corrupt.zip"
    bad_copy.write_bytes(zip_path.read_bytes()[:-16])
    bad_verdict = zip_audit.verify_zip_archive(bad_copy, expected)
    assert bad_verdict["passed_zip_audit"] == 0
    assert bad_verdict["refused"] == 1

    with pytest.raises(ValueError):
        zip_audit.classify_bundle_group("unknown_folder/file.txt")

    assert (
        zip_audit.classify_bundle_group("04_large_run_3rlp_inputs/pymol_visuals/pymol/a.pse")
        == "04_receptors_and_ligands"
    )
    assert (
        zip_audit.classify_bundle_group("04_large_run_3rlp_inputs/file_forensics_audit/FILE_FORENSICS_REPORT.md")
        == "04_configs_and_audit"
    )
