#!/usr/bin/env python3
"""Two-sided unit tests for hsp90_3rlp_pymol_visuals structure export, alignment, and PNG validation."""

from __future__ import annotations

import csv
from pathlib import Path
import sys

import numpy as np
from PIL import Image
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

SCRIPT_DIR = Path(__file__).resolve().parent.parent / "scripts"
sys.path.insert(0, str(SCRIPT_DIR))

import build_pymol_3rlp_visuals as bpv
import build_pymol_zip as bpz


PYMOL_BIN = Path("/home/ben/miniforge3/bin/pymol")


def test_validate_png_file_accepts_valid_and_refuses_defects(tmp_path: Path) -> None:
    """Two-sided PNG validator test: valid 2400x1800 non-blank passes; blank, wrong-size, corrupt, undocumented fail."""
    # Positive: 2400x1800 with 20% non-white region and commentary
    valid_png = tmp_path / "valid.png"
    valid_md = tmp_path / "valid.commentary.md"
    arr = np.full((1800, 2400, 3), 255, dtype=np.uint8)
    arr[300:1200, 400:1360] = (20, 80, 160)
    Image.fromarray(arr).save(valid_png)
    valid_md.write_text("# Valid\nHsp90 alpha (3RLP) pocket view.\n", encoding="utf-8")
    res_ok = bpv.validate_png_file(valid_png, valid_md)
    assert res_ok["valid"] == 1
    assert res_ok["width_px"] == 2400
    assert res_ok["height_px"] == 1800
    assert 0.03 <= res_ok["non_bg_fraction"] <= 0.90

    # Negative 1: all-white blank canvas
    blank_png = tmp_path / "blank.png"
    Image.new("RGB", (2400, 1800), (255, 255, 255)).save(blank_png)
    res_blank = bpv.validate_png_file(blank_png, valid_md)
    assert res_blank["valid"] == 0
    assert "non_bg_out_of_range" in res_blank["reason"]

    # Negative 2: wrong resolution
    small_png = tmp_path / "small.png"
    Image.fromarray(arr[:600, :800]).save(small_png)
    res_small = bpv.validate_png_file(small_png, valid_md)
    assert res_small["valid"] == 0
    assert "wrong_dims" in res_small["reason"]

    # Negative 3: truncated corrupt bytes
    corrupt_png = tmp_path / "corrupt.png"
    corrupt_png.write_bytes(b"\x89PNG\r\n\x1a\nbadbytes")
    res_corrupt = bpv.validate_png_file(corrupt_png, valid_md)
    assert res_corrupt["valid"] == 0
    assert "corrupt_png" in res_corrupt["reason"]

    # Negative 4: missing commentary
    res_nocmt = bpv.validate_png_file(valid_png, tmp_path / "does_not_exist.commentary.md")
    assert res_nocmt["valid"] == 0
    assert "missing_commentary" in res_nocmt["reason"]


def test_kabsch_transform_recovers_known_rigid_motion() -> None:
    """Two-sided Kabsch alignment test: exact recovery of rigid rotation+translation; raises on mismatched shapes."""
    rng = np.random.default_rng(42)
    target = rng.normal(0.0, 5.0, size=(20, 3))
    theta = 0.73
    rot_true = np.array(
        [
            [np.cos(theta), -np.sin(theta), 0.0],
            [np.sin(theta), np.cos(theta), 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    trans_true = np.array([12.5, -4.2, 33.1])
    mobile = (target - trans_true) @ rot_true  # inverse transform
    rot_est, trans_est, rmsd = bpv.kabsch_transform(mobile, target)
    recovered = bpv.apply_rigid_transform(mobile, rot_est, trans_est)
    assert rmsd < 1e-10
    assert np.allclose(recovered, target, atol=1e-10)

    with pytest.raises(ValueError):
        bpv.kabsch_transform(mobile[:5], target[:6])


def test_split_and_pocket_cutout_filtering(tmp_path: Path) -> None:
    """Verify SDF export preserves atom counts and 10 A pocket cutout excludes distant residues."""
    mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(mol, randomSeed=1)
    mol.SetProp("_Name", "cmpd 99")
    sdf_in = tmp_path / "input.sdf"
    w = Chem.SDWriter(str(sdf_in))
    w.write(mol)
    w.close()

    out_dir = tmp_path / "split"
    rows = bpv.split_and_export_ligands(sdf_in, out_dir)
    assert len(rows) == 1
    assert rows[0]["n_atoms_source_sdf"] == mol.GetNumAtoms()
    assert rows[0]["n_atoms_exported_sdf"] == mol.GetNumAtoms()

    # Create synthetic receptor PDB with one near residue (at origin) and one far residue (at x=30 A)
    rec_pdb = tmp_path / "rec.pdb"
    lines = [
        bpv.format_pdb_line("ATOM", 1, "CA", "ALA", "A", 10, np.array([2.0, 0.0, 0.0]), "C"),
        bpv.format_pdb_line("ATOM", 2, "CA", "GLY", "A", 99, np.array([30.0, 0.0, 0.0]), "C"),
        bpv.format_pdb_line("HETATM", 3, "O", "HOH", "W", 901, np.array([25.0, 0.0, 0.0]), "O"),
        "END\n",
    ]
    rec_pdb.write_text("".join(lines), encoding="utf-8")

    cut_pdb = tmp_path / "cutout.pdb"
    meta = bpv.export_pocket_cutout_pdb(rec_pdb, rows[0]["mol"], cut_pdb, radius_a=10.0, always_include_chain_w=True)
    assert meta["n_protein_residues"] == 1
    assert meta["n_waters"] == 1
    assert meta["n_ligand_atoms"] == mol.GetNumAtoms()
    txt = cut_pdb.read_text(encoding="utf-8")
    assert "ALA A  10" in txt
    assert "GLY A  99" not in txt
    assert "HOH W 901" in txt


def test_validate_single_structure_file_two_sided(tmp_path: Path) -> None:
    """Verify valid PDB/SDF return 1 while empty PDB, atomless PDB, corrupt SDF, and corrupt PSE return 0."""
    good_pdb = tmp_path / "good.pdb"
    good_pdb.write_text(
        bpv.format_pdb_line("ATOM", 1, "CA", "ALA", "A", 1, np.array([0.0, 0.0, 0.0]), "C") + "END\n",
        encoding="utf-8",
    )
    assert bpv.validate_single_structure_file(good_pdb, PYMOL_BIN, tmp_path / "p1") == 1

    empty_pdb = tmp_path / "empty.pdb"
    empty_pdb.write_text("", encoding="utf-8")
    assert bpv.validate_single_structure_file(empty_pdb, PYMOL_BIN, tmp_path / "p2") == 0

    noatom_pdb = tmp_path / "noatom.pdb"
    noatom_pdb.write_text("REMARK empty\nEND\n", encoding="utf-8")
    assert bpv.validate_single_structure_file(noatom_pdb, PYMOL_BIN, tmp_path / "p3") == 0

    bad_sdf = tmp_path / "bad.sdf"
    bad_sdf.write_text("bad\n  broken\n\n 99 99 0\nM  END\n$$$$\n", encoding="utf-8")
    assert bpv.validate_single_structure_file(bad_sdf, PYMOL_BIN, tmp_path / "p4") == 0

    bad_pse = tmp_path / "bad.pse"
    bad_pse.write_bytes(b"INVALID_PSE_STREAM")
    assert bpv.validate_single_structure_file(bad_pse, PYMOL_BIN, tmp_path / "p5") == 0


def test_pymol_zip_build_and_verify_two_sided(tmp_path: Path) -> None:
    """Two-sided PyMOL zip test: 11 clean groups pass CRC+SHA-256 while truncated zip and unknown paths fail."""
    staging = tmp_path / "staging"
    sample_members = [
        "README.md",
        "01_pymol_sessions/hsp90_3rlp_master_inspection.pse",
        "01_pymol_sessions/hsp90_3rlp_master_inspection.pml",
        "02_raytraced_3d_pics_and_2d_grids/pymol_01_pocket_overview_11_ligands.png",
        "02_raytraced_3d_pics_and_2d_grids/pymol_01_pocket_overview_11_ligands.commentary.md",
        "02_raytraced_3d_pics_and_2d_grids/hsp90_11_ligands_2d_grid.png",
        "02_raytraced_3d_pics_and_2d_grids/water_clash_by_ligand_and_water.png",
        "03_pocket_cutout_and_source_structures/hsp90_3rlp_pocket_10A_with_crystal_waters_and_cmpd7.pdb",
        "03_pocket_cutout_and_source_structures/cmpd_7.sdf",
        "03_pocket_cutout_and_source_structures/ligands.sdf",
        "04_forensic_and_best_practice_reports/FILE_FORENSICS_REPORT.md",
        "04_forensic_and_best_practice_reports/INPUT_BEST_PRACTICE_REPORT.md",
    ]
    for rel in sample_members:
        p = staging / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(f"payload:{rel}\n".encode("utf-8"))

    zip_path = tmp_path / "out" / "pymol.zip"
    manifest_path = tmp_path / "out" / "pymol.MANIFEST.tsv"
    sha_path = tmp_path / "out" / "pymol.sha256"
    data_dir = tmp_path / "data"

    summary = bpz.build_and_verify_pymol_zip(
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

    with (data_dir / "pymol_zip_audit.csv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 11
    assert all(r["all_members_crc_and_sha256_ok"] == "1" for r in rows)

    with (data_dir / "pymol_zip_planted_corruptions.csv").open("r", encoding="utf-8") as fh:
        prows = list(csv.DictReader(fh))
    assert len(prows) == 8
    assert all(r["passed_zip_audit"] == "0" and r["refused"] == "1" for r in prows)

    # Corrupting a copy of the built zip must fail verify_zip_archive
    expected = {
        rel: ((staging / rel).stat().st_size, bpz.zip_core.sha256_file(staging / rel))
        for rel in sample_members
    }
    bad_zip = tmp_path / "out" / "corrupt.zip"
    bad_zip.write_bytes(zip_path.read_bytes()[:-16])
    bad_verdict = bpz.zip_core.verify_zip_archive(bad_zip, expected)
    assert bad_verdict["passed_zip_audit"] == 0
    assert bad_verdict["refused"] == 1

    with pytest.raises(ValueError):
        bpz.classify_pymol_zip_group("unexpected_dir/foo.txt")

    readme = bpz.build_pymol_zip_readme(
        {
            "min_dist_crystal_water_cmpd_12_a": 0.2026,
            "min_dist_crystal_water_cmpd_7_a": 2.9564,
            "min_dist_crystal_water_cmpd_8_a": 2.9564,
            "min_dist_crystal_water_cmpd_9_a": 1.7932,
            "min_dist_gcmc_water_cmpd_9_a": 2.4193,
            "n_gcmc_waters_8A_cmpd_9": 44,
            "gcmc_ca_rmsd_a": 0.8748,
        }
    )
    assert "\u2014" not in readme
    assert "endpoint" not in readme.lower()
