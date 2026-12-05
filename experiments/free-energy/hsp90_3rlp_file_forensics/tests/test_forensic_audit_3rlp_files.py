"""Two-sided unit tests for hsp90_3rlp_file_forensics."""

from __future__ import annotations

import bz2
import json
from pathlib import Path
import sys

import numpy as np
import pytest

EXP_DIR = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = EXP_DIR / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import forensic_audit_3rlp_files as ff


def test_pdb_parser_his_tautomer_and_defects_two_sided(tmp_path: Path) -> None:
    good_pdb = tmp_path / "good.pdb"
    good_pdb.write_text(
        "CRYST1   32.000   32.000   32.000  90.00  90.00  90.00 P 1           1\n"
        "ATOM      1  N   HIS A   1       0.000   0.000   0.000  1.00  0.00           N\n"
        "ATOM      2  CA  HIS A   1       1.450   0.000   0.000  1.00  0.00           C\n"
        "ATOM      3  ND1 HIS A   1       2.500   1.000   0.000  1.00  0.00           N\n"
        "ATOM      4  NE2 HIS A   1       3.500   1.000   0.000  1.00  0.00           N\n"
        "ATOM      5  HD1 HIS A   1       2.500   2.000   0.000  1.00  0.00           H\n"
        "HETATM    6  O   HOH W 901      10.000  10.000  10.000  1.00  0.00           O\n"
        "END\n",
        encoding="utf-8",
    )
    parsed = ff.parse_pdb_file(good_pdb)
    assert not parsed.has_nonfinite
    assert parsed.cryst1_abc_nm == pytest.approx((3.2, 3.2, 3.2))
    assert len(parsed.protein_residues) == 1
    assert parsed.protein_residues[0].his_tautomer == "HID"
    assert parsed.protein_residues[0].n_heavy == 4
    assert parsed.protein_residues[0].n_h == 1
    assert len(parsed.water_oxygens) == 1
    assert len(parsed.ghost_residues) == 0

    # Planted NaN and ghost water must fail closed
    bad_pdb = tmp_path / "bad.pdb"
    bad_pdb.write_text(
        "ATOM      1  CA  ALA A   1         NaN   0.000   0.000  1.00  0.00           C\n"
        "HETATM    2  O   GHO W 999      10.000  10.000  10.000  1.00  0.00           O\n"
        "END\n",
        encoding="utf-8",
    )
    bad = ff.parse_pdb_file(bad_pdb)
    assert bad.has_nonfinite
    assert len(bad.ghost_residues) == 1


def test_prmtop_parser_two_sided(tmp_path: Path) -> None:
    prmtop = tmp_path / "mini.prmtop"
    q = 1.0 * ff.AMBER_CHARGE_SCALE
    prmtop.write_text(
        "%VERSION  VERSION_STAMP = V0001.000\n"
        "%FLAG RESIDUE_LABEL\n"
        "%FORMAT(20a4)\n"
        "HIP WAT \n"
        "%FLAG RESIDUE_POINTER\n"
        "%FORMAT(10I8)\n"
        "       1       4\n"
        "%FLAG ATOM_NAME\n"
        "%FORMAT(20a4)\n"
        "ND1 HD1 HE2 O   \n"
        "%FLAG ATOMIC_NUMBER\n"
        "%FORMAT(10I8)\n"
        "       7       1       1       8\n"
        "%FLAG CHARGE\n"
        "%FORMAT(5E16.8)\n"
        f"{q:16.8E}{0.0:16.8E}{0.0:16.8E}{0.0:16.8E}\n",
        encoding="utf-8",
    )
    res = ff.parse_prmtop_protein_residues(prmtop)
    assert len(res) == 1
    assert res[0].his_tautomer == "HIP"
    assert res[0].n_heavy == 1
    assert res[0].n_h == 2
    assert res[0].charge_e == pytest.approx(1.0, abs=1e-4)


def test_nonbonded_clash_detector_two_sided(tmp_path: Path) -> None:
    # Bonded pair via CONECT at 1.35 A is excluded; non-bonded pair at 3.5 A passes
    clean = tmp_path / "clean.pdb"
    clean.write_text(
        "ATOM      1  C1x UNK X   0       0.000   0.000   0.000  1.00  0.50           C\n"
        "ATOM      2  C2x UNK X   0       1.350   0.000   0.000  1.00  0.50           C\n"
        "ATOM      3  CA  ALA A   1       5.000   0.000   0.000  1.00  0.00           C\n"
        "CONECT    1    2\n"
        "END\n",
        encoding="utf-8",
    )
    res_clean = ff.compute_hybrid_pdb_nonbonded_min_dist(ff.parse_pdb_file(clean))
    assert res_clean["all_min_nb_dist_A"] == pytest.approx(3.65, abs=1e-3)

    # Non-bonded clash at 0.8 A must be caught
    clash = tmp_path / "clash.pdb"
    clash.write_text(
        "ATOM      1  C1x UNK X   0       0.000   0.000   0.000  1.00  0.50           C\n"
        "ATOM      2  CA  ALA A   1       0.800   0.000   0.000  1.00  0.00           C\n"
        "END\n",
        encoding="utf-8",
    )
    res_clash = ff.compute_hybrid_pdb_nonbonded_min_dist(ff.parse_pdb_file(clash))
    assert res_clash["inter_res_min_nb_dist_A"] == pytest.approx(0.8, abs=1e-3)


def test_min_heavy_atom_distance_recovery() -> None:
    lig = np.array([[0.0, 0.0, 0.0], [1.5, 0.2, -0.3]], dtype=np.float64)
    probe = lig[1] + np.array([4.25, 0.0, 0.0])
    d, idx_a, idx_b = ff.min_heavy_atom_distance(lig, probe[None, :])
    assert d == pytest.approx(4.25, abs=1e-9)
    assert idx_a == 1
    assert idx_b == 0


def test_openmm_xml_box_and_ghost_two_sided(tmp_path: Path) -> None:
    xml_ok = (
        "<System>\n"
        "  <PeriodicBoxVectors>\n"
        "    <A x=\"3.2\" y=\"0\" z=\"0\"/>\n"
        "    <B x=\"0\" y=\"3.2\" z=\"0\"/>\n"
        "    <C x=\"0\" y=\"0\" z=\"3.2\"/>\n"
        "  </PeriodicBoxVectors>\n"
        "  <Particles>\n"
        "    <Particle mass=\"12.01\"/>\n"
        "    <Particle mass=\"16.0\"/>\n"
        "    <Particle mass=\"1.008\"/>\n"
        "    <Particle mass=\"1.008\"/>\n"
        "  </Particles>\n"
        "  <Constraints>\n"
        "    <Constraint d=\"0.15139\" p1=\"2\" p2=\"3\"/>\n"
        "  </Constraints>\n"
        "  <Forces>\n"
        "    <Force type=\"NonbondedForce\">\n"
        "      <Particles>\n"
        "        <Particle q=\"0.0\" eps=\"0.3\"/>\n"
        "        <Particle q=\"-0.834\" eps=\"0.636\"/>\n"
        "        <Particle q=\"0.417\" eps=\"0.0\"/>\n"
        "        <Particle q=\"0.417\" eps=\"0.0\"/>\n"
        "      </Particles>\n"
        "    </Force>\n"
        "  </Forces>\n"
        "</System>\n"
    )
    xml_p = tmp_path / "ok.xml.bz2"
    xml_p.write_bytes(bz2.compress(xml_ok.encode("utf-8")))
    pos_p = tmp_path / "ok.npy"
    np.save(pos_p, np.array([[0.0, 0.0, 0.0], [0.4, 0.0, 0.0], [0.49, 0.0, 0.0], [0.4, 0.09, 0.0]]))

    res = ff.parse_openmm_xml_box_and_waters(xml_p, pos_p)
    assert res["min_box_nm"] == pytest.approx(3.2)
    assert res["n_waters"] == 1
    assert res["ghost_water_particles"] == 0
    assert res["positions_finite"]
    assert res["min_water_solute_dist_A"] == pytest.approx(4.0, abs=1e-4)

    # Ghost water (eps = 0 on O) must be caught
    xml_ghost = xml_ok.replace('q="-0.834" eps="0.636"', 'q="0.0" eps="0.0"')
    xml_gp = tmp_path / "ghost.xml.bz2"
    xml_gp.write_bytes(bz2.compress(xml_ghost.encode("utf-8")))
    res_g = ff.parse_openmm_xml_box_and_waters(xml_gp, pos_p)
    assert res_g["ghost_water_particles"] == 1


def test_evaluate_planted_defects_all_fail(tmp_path: Path) -> None:
    crystal = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit/inputs/thira_staged/inputs/hsp90_kung_3rlp_crystal.pdb")
    ligs = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit/inputs/thira_staged/inputs/ligands.sdf")
    wjson = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/data/restored_buried_waters.json")
    rows = ff.evaluate_planted_defects(crystal, ligs, wjson)
    assert len(rows) == 10
    assert all(r["passed_audit"] == 0 for r in rows)
