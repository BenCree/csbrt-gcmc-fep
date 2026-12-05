"""Two-sided tests for OpenFE prepare_fep, water modes, gcmc_seeded handoff, and guards."""

from __future__ import annotations

import json
import math
from pathlib import Path
import sys

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

SRC_DIR = Path(__file__).resolve().parents[1] / "src" / "csbrt"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import cli  # noqa: E402
import prepare_fep as PF  # noqa: E402
import run_fep_leg as RFL  # noqa: E402
from pipeline_utils import validate_recorded_outputs  # noqa: E402


HSP90_DIR = Path(
    "/home/ben/code/shared/data/benchmarks/IndustryBenchmarks2024/"
    "industry_benchmarks/input_structures/prepared_structures/water_set/hsp90_kung"
)


def test_openfe_water_modes_and_gcmc_active_refusal(tmp_path: Path):
    assert PF.OPENFE_WATER_MODES == ("unseeded_dry", "crystal_retained", "gcmc_seeded")
    for mode in PF.OPENFE_WATER_MODES:
        assert PF.validate_openfe_water_mode(mode) == mode

    with pytest.raises(NotImplementedError, match="gcmc_active"):
        PF.validate_openfe_water_mode("gcmc_active")

    with pytest.raises(NotImplementedError, match="gcmc_active"):
        PF.main(["--water-mode", "gcmc_active", "--output-dir", str(tmp_path)])

    with pytest.raises(NotImplementedError, match="gcmc_active"):
        cli.stage_fep({"water_mode": "gcmc_active"}, tmp_path, dry=True)


def _write_two_ligands_with_charge_diff(sdf_path: Path) -> None:
    m1 = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    AllChem.EmbedMolecule(m1, randomSeed=11)
    m1.SetProp("_Name", "neutral_ring")
    q1 = [(-0.1 if a.GetAtomicNum() == 6 else 0.1) for a in m1.GetAtoms()]
    m1.SetProp("atom.dprop.PartialCharge", " ".join(f"{v:.6f}" for v in q1))

    m2 = Chem.AddHs(Chem.MolFromSmiles("c1ccc(C(=O)[O-])cc1"))
    AllChem.ConstrainedEmbed(m2, Chem.RemoveHs(m1), randomseed=11)
    m2.SetProp("_Name", "benzoate")
    q2_vals = [0.0] * m2.GetNumAtoms()
    q2_vals[0], q2_vals[1] = -0.5, -0.5
    m2.SetProp("atom.dprop.PartialCharge", " ".join(f"{v:.6f}" for v in q2_vals))

    writer = Chem.SDWriter(str(sdf_path))
    writer.write(m1)
    writer.write(m2)
    writer.close()


def _minimal_receptor_pdb(pdb_path: Path) -> None:
    pdb_path.write_text(
        "ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00  0.00           N\n"
        "ATOM      2  CA  GLY A   1       1.450   0.000   0.000  1.00  0.00           C\n"
        "ATOM      3  C   GLY A   1       2.000   1.400   0.000  1.00  0.00           C\n"
        "ATOM      4  O   GLY A   1       1.300   2.400   0.000  1.00  0.00           O\n"
        "ATOM      5  H1  GLY A   1      -0.300   0.900   0.000  1.00  0.00           H\n"
        "ATOM      6  N   GLY A   2       3.300   1.400   0.000  1.00  0.00           N\n"
        "ATOM      7  CA  GLY A   2       4.000   2.650   0.000  1.00  0.00           C\n"
        "ATOM      8  C   GLY A   2       5.500   2.500   0.000  1.00  0.00           C\n"
        "ATOM      9  O   GLY A   2       6.000   1.400   0.000  1.00  0.00           O\n"
        "ATOM     10  H   GLY A   2       3.700   0.500   0.000  1.00  0.00           H\n"
        "ATOM     11  N   GLY A   3       6.200   3.600   0.000  1.00  0.00           N\n"
        "ATOM     12  CA  GLY A   3       7.650   3.600   0.000  1.00  0.00           C\n"
        "ATOM     13  C   GLY A   3       8.200   5.000   0.000  1.00  0.00           C\n"
        "ATOM     14  O   GLY A   3       7.500   6.000   0.000  1.00  0.00           O\n"
        "ATOM     15  H   GLY A   3       5.700   4.500   0.000  1.00  0.00           H\n"
        "END\n"
    )


def test_charge_changing_edge_refused_unless_allowed_then_upgrades_settings(tmp_path: Path):
    pytest.importorskip("openfe")
    import gufe

    sdf_path = tmp_path / "ligs.sdf"
    rec_path = tmp_path / "rec.pdb"
    _write_two_ligands_with_charge_diff(sdf_path)
    _minimal_receptor_pdb(rec_path)

    with pytest.raises(ValueError, match="allow-charge-change"):
        PF.main([
            "--receptor-pdb", str(rec_path),
            "--water-mode", "unseeded_dry",
            "--ligands-sdf", str(sdf_path),
            "--state-a", "neutral_ring",
            "--state-b", "benzoate",
            "--output-dir", str(tmp_path / "refused"),
        ])

    out_ok = tmp_path / "allowed"
    PF.main([
        "--receptor-pdb", str(rec_path),
        "--water-mode", "unseeded_dry",
        "--ligands-sdf", str(sdf_path),
        "--state-a", "neutral_ring",
        "--state-b", "benzoate",
        "--allow-charge-change",
        "--output-dir", str(out_ok),
    ])
    marker = json.loads((out_ok / "fep_preparation.complete.json").read_text())
    assert marker["chg_diff"] == -1
    assert marker["explicit_charge_correction"] is True
    assert marker["lambda_windows"] == 22
    assert marker["n_replicas"] == 22

    tx = gufe.Transformation.from_json(file=out_ok / "solvent_transformation.json")
    assert tx.protocol.settings.alchemical_settings.explicit_charge_correction is True
    assert tx.protocol.settings.lambda_settings.lambda_windows == 22
    assert float(tx.protocol.settings.simulation_settings.production_length.m) >= 20.0


def _build_synthetic_gcmc_amber(work_dir: Path, *, ghost_water: bool = False):
    """Create minimal AMBER prmtop/rst7 with 3 GLY residues, LIG, near water, wrapped far water."""
    import parmed as pmd

    rec_pdb = work_dir / "ref_receptor.pdb"
    _minimal_receptor_pdb(rec_pdb)

    # Create toluene -> fluorotoluene SDFs sharing the same core geometry and centered near [2, 2, 2].
    m_a = Chem.AddHs(Chem.MolFromSmiles("Cc1ccccc1"))
    AllChem.EmbedMolecule(m_a, randomSeed=7)
    conf_a = m_a.GetConformer()
    pts_a = np.asarray(conf_a.GetPositions(), dtype=float)
    offset_a = np.array([2.0, 2.0, 2.0]) - pts_a.mean(axis=0)
    for idx, xyz in enumerate(pts_a + offset_a):
        conf_a.SetAtomPosition(idx, (float(xyz[0]), float(xyz[1]), float(xyz[2])))
    m_a.SetProp("_Name", "ligA")

    m_b = Chem.AddHs(Chem.MolFromSmiles("Cc1ccc(F)cc1"))
    AllChem.ConstrainedEmbed(m_b, Chem.RemoveHs(m_a), randomseed=7)
    m_b.SetProp("_Name", "ligB")

    for mol in (m_a, m_b):
        qs = [0.0] * mol.GetNumAtoms()
        qs[0], qs[1] = 0.05, -0.05
        mol.SetProp("atom.dprop.PartialCharge", " ".join(f"{v:.6f}" for v in qs))

    sdf = work_dir / "pair.sdf"
    w = Chem.SDWriter(str(sdf))
    w.write(m_a)
    w.write(m_b)
    w.close()

    struct = pmd.Structure()
    shift = np.array([5.0, 0.0, 0.0])
    box = [30.0, math.hypot(6.0, 30.0), 30.0, 90.0, 90.0, math.degrees(math.atan2(30.0, 6.0))]

    def add_atom(name: str, atomic_num: int, mass: float, xyz: np.ndarray, resname: str, resnum: int, q: float, rmin: float, eps: float):
        a = pmd.Atom(name=name, atomic_number=atomic_num, mass=mass, charge=q, rmin=rmin, epsilon=eps)
        a.type = f"T_{name}_{resname}"
        at = pmd.AtomType(a.type, None, mass, atomic_num)
        at.set_lj_params(eps, rmin)
        a.atom_type = at
        a.xx, a.xy, a.xz = float(xyz[0]), float(xyz[1]), float(xyz[2])
        struct.add_atom(a, resname, resnum, chain="A")
        return a

    ref_protein = [
        ("N", 7, 14.0, [0.0, 0.0, 0.0], "GLY", 1),
        ("CA", 6, 12.0, [1.45, 0.0, 0.0], "GLY", 1),
        ("C", 6, 12.0, [2.0, 1.4, 0.0], "GLY", 1),
        ("O", 8, 16.0, [1.3, 2.4, 0.0], "GLY", 1),
        ("H1", 1, 1.0, [-0.3, 0.9, 0.0], "GLY", 1),
        ("N", 7, 14.0, [3.3, 1.4, 0.0], "GLY", 2),
        ("CA", 6, 12.0, [4.0, 2.65, 0.0], "GLY", 2),
        ("C", 6, 12.0, [5.5, 2.5, 0.0], "GLY", 2),
        ("O", 8, 16.0, [6.0, 1.4, 0.0], "GLY", 2),
        ("H", 1, 1.0, [3.7, 0.5, 0.0], "GLY", 2),
        ("N", 7, 14.0, [6.2, 3.6, 0.0], "GLY", 3),
        ("CA", 6, 12.0, [7.65, 3.6, 0.0], "GLY", 3),
        ("C", 6, 12.0, [8.2, 5.0, 0.0], "GLY", 3),
        ("O", 8, 16.0, [7.5, 6.0, 0.0], "GLY", 3),
        ("H", 1, 1.0, [5.7, 4.5, 0.0], "GLY", 3),
    ]
    for aname, z, mass, xyz_list, rname, rnum in ref_protein:
        add_atom(aname, z, mass, np.array(xyz_list) + shift, rname, rnum, 0.0, 1.5, 0.1)

    lig_coords = np.asarray(m_a.GetConformer().GetPositions(), dtype=float) + shift
    for i, atom in enumerate(m_a.GetAtoms()):
        z = atom.GetAtomicNum()
        add_atom(f"L{i}", z, 12.0 if z > 1 else 1.0, lig_coords[i], "LIG", 4, 0.0, 1.5, 0.1)

    w1_o = np.array([2.0, 2.0, 5.0]) + shift + np.array([30.0, 0.0, 0.0])
    w2_o = np.array([2.0, 2.0, 20.0]) + shift
    for idx_w, w_o in enumerate((w1_o, w2_o), start=5):
        o_eps = 0.0 if (ghost_water and idx_w == 5) else 0.15
        o_q = 0.0 if (ghost_water and idx_w == 5) else -0.834
        h_q = 0.0 if (ghost_water and idx_w == 5) else 0.417
        add_atom("O", 8, 16.0, w_o, "HOH", idx_w, o_q, 1.77, o_eps)
        add_atom("H1", 1, 1.0, w_o + [0.95, 0.0, 0.0], "HOH", idx_w, h_q, 0.5, 0.0)
        add_atom("H2", 1, 1.0, w_o + [0.0, 0.95, 0.0], "HOH", idx_w, h_q, 0.5, 0.0)

    struct.box = box
    amber = pmd.amber.AmberParm.from_structure(struct)
    prmtop = work_dir / ("ghost.prmtop" if ghost_water else "bound.prmtop")
    rst7 = work_dir / ("ghost.rst7" if ghost_water else "bound.rst7")
    amber.save(str(prmtop), overwrite=True)
    amber.save(str(rst7), overwrite=True)
    return rec_pdb, sdf, prmtop, rst7


def test_gcmc_seeded_handoff_wraps_triclinic_shell_and_refuses_ghost(tmp_path: Path):
    pytest.importorskip("openfe")
    import gufe

    rec_pdb, sdf, prmtop, rst7 = _build_synthetic_gcmc_amber(tmp_path, ghost_water=False)
    setup_dir = tmp_path / "setup_seeded"
    PF.main([
        "--receptor-pdb", str(rec_pdb),
        "--water-mode", "gcmc_seeded",
        "--ligands-sdf", str(sdf),
        "--state-a", "ligA",
        "--state-b", "ligB",
        "--bound-prmtop", str(prmtop),
        "--bound-rst7", str(rst7),
        "--allow-ring-breaking",
        "--output-dir", str(setup_dir),
    ])
    marker = validate_recorded_outputs(setup_dir / "fep_preparation.complete.json")
    assert marker["water_mode"] == "gcmc_seeded"
    assert marker["retained_waters_in_receptor_pdb"] == 1
    assert marker["pocket_waters_6a"] == 1
    assert marker["frame_check"]["protein_ca_rmsd_angstrom"] < 1.0e-3
    assert marker["frame_check"]["ligA_self_rmsd_angstrom"] < 0.5
    assert marker["frame_check"]["mapped_core_rmsd_angstrom"] <= 1.0
    tx = gufe.Transformation.from_json(file=setup_dir / "complex_transformation.json")
    assert tx.stateA.contains(gufe.ProteinComponent)

    # Two-sided negative fixture: ghost water (epsilon=0, charge=0) must be refused.
    _, _, ghost_top, ghost_rst = _build_synthetic_gcmc_amber(tmp_path, ghost_water=True)
    with pytest.raises(ValueError, match="ghost/dummy water"):
        PF.main([
            "--receptor-pdb", str(rec_pdb),
            "--water-mode", "gcmc_seeded",
            "--ligands-sdf", str(sdf),
            "--state-a", "ligA",
            "--state-b", "ligB",
            "--bound-prmtop", str(ghost_top),
            "--bound-rst7", str(ghost_rst),
            "--allow-ring-breaking",
            "--output-dir", str(tmp_path / "setup_ghost_refused"),
        ])


@pytest.mark.skipif(not HSP90_DIR.is_dir(), reason="IndustryBenchmarks2024 water_set absent")
def test_hsp90_kung_prepare_and_dry_run_modes(tmp_path: Path):
    pytest.importorskip("openfe")
    for mode, expected_min_waters in (("unseeded_dry", 0), ("crystal_retained", 1)):
        setup_dir = tmp_path / f"setup_{mode}"
        PF.main([
            "--receptor-pdb", str(HSP90_DIR / "protein.pdb"),
            "--water-mode", mode,
            "--graphml", str(HSP90_DIR / "ligand_network.graphml"),
            "--state-a", "cmpd 12",
            "--state-b", "cmpd 10",
            "--edge-id", "cmpd_12_to_cmpd_10",
            "--allow-ring-breaking",
            "--output-dir", str(setup_dir),
        ])
        marker = validate_recorded_outputs(setup_dir / "fep_preparation.complete.json")
        if mode == "unseeded_dry":
            assert marker["retained_waters_in_receptor_pdb"] == 0
        else:
            assert marker["retained_waters_in_receptor_pdb"] >= expected_min_waters

        # Dry-run both free and bound legs via HybridTopologySetupUnit on CPU.
        for leg, tx_name in (
            ("free", "solvent_transformation.json"),
            ("bound", "complex_transformation.json"),
        ):
            dry_dir = tmp_path / f"dry_{leg}_{mode}"
            RFL.main([
                "--transformation", str(setup_dir / tx_name),
                "--leg", leg,
                "--output-dir", str(dry_dir),
                "--platform", "CPU",
                "--dry-run",
            ])
            summary = json.loads((dry_dir / "dry_run_summary.json").read_text())
            assert summary["status"] == "dry_run"
            assert summary["n_lambda_windows"] == 11
            assert abs(summary["built_system_net_charge_e"]) < 1.0e-2
