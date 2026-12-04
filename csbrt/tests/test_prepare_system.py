"""Two-sided tests for target-agnostic receptor normalization, water modes, and ligand validation."""

from __future__ import annotations

from pathlib import Path
import sys

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

SRC_DIR = Path(__file__).resolve().parents[1] / "src" / "csbrt"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from cli import bound_leg_gcmc_settings  # noqa: E402
from prepare_system import (  # noqa: E402
    normalize_receptor,
    validate_sdf_mol,
    water_mode_gcmc_enabled,
)

WATER_SET_ROOT = Path(
    "/home/ben/code/shared/data/benchmarks/IndustryBenchmarks2024/"
    "industry_benchmarks/input_structures/prepared_structures/water_set"
)


def _sample_multichain_pdb(path: Path) -> Path:
    """Create a multi-chain PDB with ACE/NME caps, ASH, CYX, HIS, NA ion, and SPC/HOH waters."""
    content = (
        "MODEL        1\n"
        "ATOM      1  CH3 ACE L   0       0.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      2  C   ACE L   0       1.500   0.000   0.000  1.00  0.00           C\n"
        "ATOM      3  O   ACE L   0       2.100   1.100   0.000  1.00  0.00           O\n"
        "ATOM      4  1H  ACE L   0      -0.300   1.000   0.000  1.00  0.00           H\n"
        "ATOM      5  N   ASP L   1       2.100  -1.200   0.000  1.00  0.00           N\n"
        "ATOM      6  CA  ASP L   1       3.500  -1.200   0.000  1.00  0.00           C\n"
        "ATOM      7  C   ASP L   1       4.000   0.200   0.000  1.00  0.00           C\n"
        "ATOM      8  O   ASP L   1       3.300   1.200   0.000  1.00  0.00           O\n"
        "ATOM      9  H1  ASP L   1       1.600  -2.000   0.000  1.00  0.00           H\n"
        "ATOM     10  HD2 ASP L   1       4.500  -2.500   0.000  1.00  0.00           H\n"
        "ATOM     11  N   CYS L   2A      5.300   0.300   0.000  1.00  0.00           N\n"
        "ATOM     12  CA  CYS L   2A      6.000   1.500   0.000  1.00  0.00           C\n"
        "ATOM     13  SG  CYS L   2A      7.200   2.000   0.000  1.00  0.00           S\n"
        "ATOM     14  N   NME L   3       7.400   1.500   0.000  1.00  0.00           N\n"
        "ATOM     15  CA  NME L   3       8.500   2.400   0.000  1.00  0.00           C\n"
        "ATOM     16  1HA NME L   3       9.200   2.000   0.000  1.00  0.00           H\n"
        "ATOM     17  N   HIS H  10      12.000   0.000   0.000  1.00  0.00           N\n"
        "ATOM     18  CA  HIS H  10      13.400   0.000   0.000  1.00  0.00           C\n"
        "ATOM     19  H   HIS H  10      11.500   0.800   0.000  1.00  0.00           H\n"
        "ATOM     20  HD1 HIS H  10      14.500   1.200   0.000  1.00  0.00           H\n"
        "ATOM     21  N   CYS H  11      14.000  -1.200   0.000  1.00  0.00           N\n"
        "ATOM     22  CA  CYS H  11      15.400  -1.200   0.000  1.00  0.00           C\n"
        "ATOM     23  SG  CYS H  11       8.800   2.000   0.000  1.00  0.00           S\n"
        "HETATM   24  NA   NA H 200      18.000   0.000   0.000  1.00  0.00          NA\n"
        "HETATM   25  O   SPC   301      20.000   0.000   0.000  0.50  0.00           O\n"
        "HETATM   26  O  BSPC   301      20.200   0.000   0.000  0.50  0.00           O\n"
        "HETATM   27  O   HOH   302      23.000   0.000   0.000  1.00  0.00           O\n"
        "HETATM   28  H2  HOH   302      23.800   0.000   0.000  1.00  0.00           H\n"
        "HETATM   29  H1  HOH   302      22.600   0.800   0.000  1.00  0.00           H\n"
        "ENDMDL\n"
        "END\n"
    )
    path.write_text(content)
    return path


def test_normalize_receptor_crystal_retained_and_unseeded_dry(tmp_path: Path):
    pdb = _sample_multichain_pdb(tmp_path / "receptor.pdb")
    out_retained = tmp_path / "retained.pdb"
    info_ret = normalize_receptor(pdb, out_retained, water_mode="crystal_retained")
    assert info_ret["n_waters_deposited_pdb"] == 2
    assert info_ret["n_waters_retained"] == 2
    assert info_ret["chains"] == ["L", "H"]
    assert info_ret["alternate_locations_stripped"] == 1
    assert info_ret["protonation_states"]["ASH"] == ["L:1"]
    assert info_ret["protonation_states"]["HID"] == ["H:10"]
    assert len(info_ret["protonation_states"]["CYX"]) == 2
    assert len(info_ret["disulfide_bonds"]) == 1
    assert info_ret["structural_ions"][0]["amber_resname"] == "Na+"

    text = out_retained.read_text()
    assert "SPC" not in text
    assert "HOH" in text
    assert "Na+" in text
    assert "MODEL " not in text

    out_dry = tmp_path / "dry.pdb"
    info_dry = normalize_receptor(pdb, out_dry, water_mode="unseeded_dry")
    assert info_dry["n_waters_deposited_pdb"] == 2
    assert info_dry["n_waters_retained"] == 0
    assert "HOH" not in out_dry.read_text()


def test_normalize_receptor_rejects_multimodel_and_unknown_hetatm(tmp_path: Path):
    bad_model = tmp_path / "multimodel.pdb"
    bad_model.write_text(
        "MODEL 1\nATOM 1 CA ALA A 1 0.0 0.0 0.0 1.0 0.0 C\nENDMDL\n"
        "MODEL 2\nATOM 1 CA ALA A 1 0.0 0.0 0.0 1.0 0.0 C\nENDMDL\nEND\n"
    )
    with pytest.raises(ValueError, match="MODEL"):
        normalize_receptor(bad_model, tmp_path / "out.pdb", water_mode="unseeded_dry")

    bad_res = tmp_path / "bad_het.pdb"
    bad_res.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      2  HA  ALA A   1       0.000   1.000   0.000  1.00  0.00           H\n"
        "HETATM    3  C1  UNK A   2       5.000   0.000   0.000  1.00  0.00           C\n"
        "END\n"
    )
    with pytest.raises(ValueError, match="Unsupported receptor residue"):
        normalize_receptor(bad_res, tmp_path / "out2.pdb", water_mode="unseeded_dry")


def test_water_mode_gcmc_routing():
    assert water_mode_gcmc_enabled("unseeded_dry") is False
    assert water_mode_gcmc_enabled("crystal_retained") is False
    assert water_mode_gcmc_enabled("gcmc_seeded") is False
    assert water_mode_gcmc_enabled("gcmc_active") is True
    with pytest.raises(ValueError):
        water_mode_gcmc_enabled("invalid_mode")

    cfg_active = bound_leg_gcmc_settings(
        {
            "water_mode": "gcmc_active",
            "gcmc_radius": "12 A",
            "gcmc_frequency": "5 ps",
            "gcmc_num_attempts": 100,
            "num_ghosts": 30,
        }
    )
    assert cfg_active["gcmc"] is True
    assert cfg_active["gcmc_radius"] == "12 A"
    assert cfg_active["num_ghosts"] == 30

    cfg_seeded = bound_leg_gcmc_settings({"water_mode": "gcmc_seeded"})
    assert cfg_seeded["gcmc"] is False


def test_validate_sdf_mol_handles_iodine_and_rejects_charge_mismatch():
    mol = Chem.AddHs(Chem.MolFromSmiles("Ic1ccccc1"))
    AllChem.EmbedMolecule(mol, randomSeed=1)
    mol.SetProp("_Name", "iodobenzene")
    checked, title, charge, mult = validate_sdf_mol(mol)
    assert title == "iodobenzene"
    assert charge == 0
    assert mult == 1
    assert any(a.GetAtomicNum() == 53 for a in checked.GetAtoms())

    mol.SetProp("charge", "1")
    with pytest.raises(ValueError, match="charge metadata"):
        validate_sdf_mol(mol)


@pytest.mark.skipif(not WATER_SET_ROOT.is_dir(), reason="IndustryBenchmarks2024 water_set absent")
def test_water_set_thrombin_and_brd4_normalize_cleanly(tmp_path: Path):
    for target in ("brd4", "thrombin", "urokinase"):
        pdb = WATER_SET_ROOT / target / "protein.pdb"
        ret = normalize_receptor(pdb, tmp_path / f"{target}_ret.pdb", water_mode="crystal_retained")
        dry = normalize_receptor(pdb, tmp_path / f"{target}_dry.pdb", water_mode="unseeded_dry")
        assert ret["n_waters_deposited_pdb"] > 0
        assert ret["n_waters_retained"] == ret["n_waters_deposited_pdb"]
        assert dry["n_waters_retained"] == 0
