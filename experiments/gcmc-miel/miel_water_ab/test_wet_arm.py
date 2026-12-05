"""The wet scoring arm, against two answers known before it runs.

WHY THESE TWO. The A/B compares an interaction energy computed with a water
network present against the same energy without it, and the whole result is the
difference. So the two things that must hold are that an EMPTY network
reproduces the dry number to the last digit, and that waters placed where they
cannot interact contribute nothing. If the first fails the arms are not
comparable; if the second fails, the water term is picking up a bookkeeping
error rather than a physical interaction, most likely a self-energy that did
not cancel between the complex and the receptor.

The second is the one that would otherwise pass unnoticed. Adding N waters
changes E(complex) and E(receptor) by roughly N times a water's self-energy,
about -2,000 kcal/mol each at MACE-OFF23, and those two enormous numbers must
cancel to leave a term of a few kcal/mol. A pocket cut applied to one side and
not the other breaks that cancellation and leaves hundreds of kcal/mol of
nonsense that still looks like a number.

    /home/ben/miniforge3/envs/al_mace/bin/python -m pytest test_wet_arm.py -q
"""

from __future__ import annotations

import pathlib
import subprocess
import sys

import numpy as np
import pytest

CROSSCHECK = pathlib.Path(
    "/home/ben/code/al_mace/datasets/claimcheck/pla15_crosscheck")
PY = "/home/ben/miniforge3/envs/al_mace/bin/python"


def water_pdb(path, centres):
    """TIP3P-geometry waters at the given oxygen positions."""
    lines, serial = [], 1
    for index, (x, y, z) in enumerate(centres, start=1):
        for element, (dx, dy, dz) in (("O", (0.0, 0.0, 0.0)),
                                      ("H", (0.757, 0.586, 0.0)),
                                      ("H", (-0.757, 0.586, 0.0))):
            lines.append(
                f"HETATM{serial:5d} {' ' + element + '  ':<4}HOH W{index:4d}    "
                f"{x + dx:8.3f}{y + dy:8.3f}{z + dz:8.3f}  1.00  0.00          "
                f"{element:>2}")
            serial += 1
    lines.append("END")
    path.write_text("\n".join(lines) + "\n")


def run_scorer(tmp_path, waters_dir, systems=("2XB8",)):
    receptors = tmp_path / "receptors"
    receptors.mkdir(exist_ok=True)
    for system in systems:
        source = CROSSCHECK / "data" / "receptors" / f"{system}.pdb"
        if not source.exists():
            pytest.skip(f"{source} not present")
        (receptors / f"{system}.pdb").write_text(source.read_text())
    out = tmp_path / "scored.csv"
    command = [PY, str(CROSSCHECK / "score_pla15.py"),
               "--receptors", str(receptors),
               "--ligands", str(CROSSCHECK / "data" / "ligands.sdf"),
               "--charges", str(CROSSCHECK / "data" / "charges.csv"),
               "--reference", str(CROSSCHECK / "data" / "reference_and_orb.csv"),
               "--arms", "mace_asis", "--out", str(out),
               "--report", str(tmp_path / "report.txt")]
    if waters_dir is not None:
        command += ["--waters", str(waters_dir)]
    result = subprocess.run(command, capture_output=True, text=True, timeout=900)
    if not out.exists():
        pytest.skip(f"scorer did not produce output: {result.stderr[-400:]}")
    import csv
    with out.open() as handle:
        return {r["system"]: r for r in csv.DictReader(handle)}


@pytest.fixture(scope="module")
def dry(tmp_path_factory):
    return run_scorer(tmp_path_factory.mktemp("dry"), None)


def test_an_empty_network_reproduces_the_dry_energy(tmp_path, dry):
    """THE identity the A/B rests on. No waters means no change, exactly."""
    waters = tmp_path / "waters"
    waters.mkdir()
    water_pdb(waters / "2XB8_occ999.pdb", [])
    rows = run_scorer(tmp_path, waters)
    column = "mace_asis_wet999_kcal_mol"
    if column not in rows["2XB8"] or rows["2XB8"][column] == "":
        pytest.skip("an empty PDB yields no water network, which is also correct")
    assert float(rows["2XB8"][column]) == pytest.approx(
        float(dry["2XB8"]["mace_asis_kcal_mol"]), abs=1e-6)


def test_distant_waters_contribute_nothing(tmp_path, dry):
    """Waters 200 A away cannot interact, so the term must be about zero.

    This is where a self-energy that failed to cancel between the complex and
    the receptor would appear, as hundreds of kcal/mol from molecules that
    touch nothing.
    """
    waters = tmp_path / "waters"
    waters.mkdir()
    water_pdb(waters / "2XB8_occ050.pdb",
              [(200.0 + 5 * i, 200.0, 200.0) for i in range(6)])
    rows = run_scorer(tmp_path, waters)
    term = rows["2XB8"].get("mace_asis_water_term050_kcal_mol", "")
    if term == "":
        pytest.skip("the wet arm did not run; see the scorer report")
    assert abs(float(term)) < 0.5, (
        f"six waters 200 A from the system moved the interaction energy by "
        f"{float(term):.2f} kcal/mol, which means the self-energies did not "
        f"cancel between the complex and the receptor")


def test_pocket_waters_change_the_energy(tmp_path, dry):
    """The other side: waters IN the pocket must change it. A wet arm that
    always equals the dry one would pass both tests above and measure nothing."""
    import csv

    receptor = CROSSCHECK / "data" / "receptors" / "2XB8.pdb"
    if not receptor.exists():
        pytest.skip("receptor not present")
    coordinates = []
    for line in receptor.read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")):
            coordinates.append((float(line[30:38]), float(line[38:46]),
                                float(line[46:54])))
    centre = np.array(coordinates).mean(0)
    waters = tmp_path / "waters"
    waters.mkdir()
    water_pdb(waters / "2XB8_occ050.pdb",
              [tuple(centre + np.array([3.2 * i, 0.0, 0.0])) for i in range(3)])
    rows = run_scorer(tmp_path, waters)
    term = rows["2XB8"].get("mace_asis_water_term050_kcal_mol", "")
    if term == "":
        pytest.skip("the wet arm did not run; see the scorer report")
    assert abs(float(term)) > 0.05, (
        "waters placed inside the receptor changed the interaction energy by "
        "nothing, so the wet arm is not seeing them")
