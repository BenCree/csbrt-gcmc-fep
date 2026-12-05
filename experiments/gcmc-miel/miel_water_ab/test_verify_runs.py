"""Two-sided fixtures for every check. A check that cannot fail is worse than none.

Each check gets a known-good case and a known-bad one built from synthetic data,
because the defect to avoid is a checker that passes everything. `check_crashes.sh`
stopped being read four separate times on this project for exactly that reason.

The third case matters as much as the first two: a check whose input is absent
must SKIP, never PASS. A table that cannot tell "this was fine" from "this could
not be looked at" is the thing these checks exist to replace.

    /home/ben/miniforge3/envs/openfe2/bin/python -m pytest test_verify_runs.py -q
"""

from __future__ import annotations

import csv
import json

import numpy as np
import pytest

from verify_runs import (FAIL, PASS, SKIP, energy_drift, energy_finite,
                         ghost_ceiling, water_settled)


def write_trace(directory, counts, phase="prod"):
    path = directory / "trace.csv"
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["cycle", "phase", "n_waters"])
        for index, value in enumerate(counts):
            writer.writerow([index, phase, value])
    return path


def write_state(directory, energies, name="state.csv"):
    path = directory / name
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(['#"Step"', '"Potential Energy (kJ/mole)"'])
        for index, value in enumerate(energies):
            writer.writerow([index, value])
    # DictReader takes the header verbatim, so the column is quoted exactly as
    # OpenMM writes it. A check that only matched an unquoted name would skip
    # every real run and report a clean pass.
    return path


# ---------------------------------------------------------------- water_settled

def test_water_settled_passes_on_a_flat_series(tmp_path):
    rng = np.random.default_rng(0)
    write_trace(tmp_path, 20 + rng.normal(0, 1.0, 400))
    check = water_settled(tmp_path, tolerance=0.5)
    assert check.verdict == PASS, check.reason
    assert abs(check.value) < 0.5


def test_water_settled_fails_on_a_rising_series(tmp_path):
    """The defect this exists for: a pocket still filling."""
    write_trace(tmp_path, np.linspace(10, 25, 400))
    check = water_settled(tmp_path, tolerance=0.5)
    assert check.verdict == FAIL
    assert check.value > 5.0


def test_water_settled_catches_a_slow_rise_a_short_window_would_miss(tmp_path):
    """A monotone series looks stable over any short window, which is why the
    test is half against half rather than the last N cycles."""
    write_trace(tmp_path, np.linspace(20.0, 21.5, 400))
    assert water_settled(tmp_path, tolerance=0.5).verdict == FAIL


def test_water_settled_skips_without_a_trace(tmp_path):
    check = water_settled(tmp_path)
    assert check.verdict == SKIP
    assert "trace" in check.reason


# ---------------------------------------------------------------- ghost_ceiling

def test_ghost_ceiling_passes_below_the_cap(tmp_path):
    write_trace(tmp_path, np.full(300, 25.0))
    (tmp_path / "timing.json").write_text(json.dumps({"n_ghosts": 200}))
    assert ghost_ceiling(tmp_path).verdict == PASS


def test_ghost_ceiling_fails_against_the_cap(tmp_path):
    """A capped run is FLAT, so every equilibration test calls it settled. This
    is the only check that can catch it, and it is why the pair below matters:
    the same flat series passes with a large ghost supply and fails with a
    small one, which no property of the series alone could distinguish."""
    counts = np.full(300, 30.0)
    write_trace(tmp_path, counts)
    (tmp_path / "timing.json").write_text(json.dumps({"n_ghosts": 30}))
    assert ghost_ceiling(tmp_path).verdict == FAIL
    assert water_settled(tmp_path).verdict == PASS, (
        "the point of the pair: the settling check cannot see a ceiling")


def test_ghost_ceiling_skips_when_the_supply_is_not_recorded(tmp_path):
    write_trace(tmp_path, np.full(300, 28.0))
    (tmp_path / "timing.json").write_text(json.dumps({"sampler": "standard"}))
    check = ghost_ceiling(tmp_path)
    assert check.verdict == SKIP
    assert "n_ghosts" in check.reason


# ---------------------------------------------------------------- energy checks

def test_energy_finite_passes_on_ordinary_energies(tmp_path):
    rng = np.random.default_rng(1)
    write_state(tmp_path, -300000 + rng.normal(0, 500, 200))
    assert energy_finite(tmp_path).verdict == PASS


def test_energy_finite_fails_on_a_blow_up(tmp_path):
    values = list(-300000 + np.random.default_rng(2).normal(0, 500, 199)) + [1e12]
    write_state(tmp_path, values)
    check = energy_finite(tmp_path)
    assert check.verdict == FAIL
    assert check.value == 1.0


def test_energy_finite_fails_on_nan(tmp_path):
    values = list(-300000 + np.random.default_rng(3).normal(0, 500, 199)) + ["nan"]
    path = tmp_path / "state.csv"
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(['#"Step"', '"Potential Energy (kJ/mole)"'])
        for index, value in enumerate(values):
            writer.writerow([index, value])
    assert energy_finite(tmp_path).verdict == FAIL


def test_energy_drift_passes_on_a_settled_run(tmp_path):
    rng = np.random.default_rng(4)
    write_state(tmp_path, -300000 + rng.normal(0, 500, 400))
    assert energy_drift(tmp_path).verdict == PASS


def test_energy_drift_fails_on_a_run_still_relaxing(tmp_path):
    rng = np.random.default_rng(5)
    write_state(tmp_path, np.linspace(-295000, -305000, 400) + rng.normal(0, 200, 400))
    check = energy_drift(tmp_path)
    assert check.verdict == FAIL
    assert check.value < -1.0


def test_energy_drift_is_scale_free(tmp_path, tmp_path_factory):
    """The same relative drift must fail whether the system is large or small.
    A threshold in kJ/mol would pass every big system and fail every small one."""
    rng = np.random.default_rng(6)
    small = tmp_path
    write_state(small, np.linspace(-1000, -1100, 400) + rng.normal(0, 2, 400))
    large = tmp_path_factory.mktemp("large")
    write_state(large, np.linspace(-1e6, -1.1e6, 400) + rng.normal(0, 2000, 400))
    assert energy_drift(small).verdict == FAIL
    assert energy_drift(large).verdict == FAIL


def test_energy_drift_fails_on_a_constant_energy(tmp_path):
    """No thermostatted run produces a constant potential energy, so a flat
    column means the writer stalled or the column is the wrong one."""
    write_state(tmp_path, np.full(200, -300000.0))
    assert energy_drift(tmp_path).verdict == FAIL


def test_energy_checks_skip_without_a_state_file(tmp_path):
    assert energy_finite(tmp_path).verdict == SKIP
    assert energy_drift(tmp_path).verdict == SKIP


# ------------------------------------------------- structural checks, on a
# synthetic system small enough to reason about and real enough to exercise the
# same MDAnalysis paths the campaign uses.

def synthetic(tmp_path, n_frames=10, ligand_offset=0.0, box=60.0, split=False,
              freeze_from=None):
    """A protein of 20 residues plus a 5-atom ligand, written as PDB and DCD.

    `ligand_offset` walks the ligand away from the protein, `split` wraps half
    the protein across the boundary, and `freeze_from` repeats a frame. Each
    knob turns exactly one check from PASS to FAIL, which is what makes the
    fixture two-sided rather than a smoke test of the reader.
    """
    import MDAnalysis as mda

    n_protein, n_ligand = 20, 5
    total = n_protein + n_ligand
    universe = mda.Universe.empty(total, n_residues=n_protein + 1,
                                  atom_resindex=list(range(n_protein)) + [n_protein] * n_ligand,
                                  residue_segindex=[0] * (n_protein + 1),
                                  trajectory=True)
    universe.add_TopologyAttr("name", ["CA"] * n_protein + ["C1", "C2", "C3",
                                                            "C4", "C5"])
    universe.add_TopologyAttr("type", ["C"] * total)
    universe.add_TopologyAttr("element", ["C"] * total)
    universe.add_TopologyAttr("resname", ["ALA"] * n_protein + ["LIG"])
    universe.add_TopologyAttr("resid", list(range(1, n_protein + 2)))
    universe.add_TopologyAttr("segid", ["A"])
    universe.add_TopologyAttr("record_type",
                              ["ATOM"] * n_protein + ["HETATM"] * n_ligand)

    rng = np.random.default_rng(0)
    base = np.zeros((total, 3))
    base[:n_protein] = rng.uniform(0, 12, (n_protein, 3)) + 20.0
    base[n_protein:] = base[:n_protein].mean(0) + rng.uniform(-1.5, 1.5,
                                                              (n_ligand, 3))
    frames = []
    for index in range(n_frames):
        positions = base.copy()
        if freeze_from is not None and index >= freeze_from:
            positions = frames[freeze_from - 1].copy()
        else:
            positions += rng.normal(0, 0.05, positions.shape)
            positions[n_protein:] += ligand_offset * index / max(n_frames - 1, 1)
            if split:
                positions[: n_protein // 2] += box      # wrapped a whole box away
        frames.append(positions)

    topology = tmp_path / "system.pdb"
    universe.load_new(np.array(frames[:1]), order="fac")
    universe.dimensions = [box, box, box, 90.0, 90.0, 90.0]
    universe.atoms.write(str(topology))

    trajectory = tmp_path / "traj.dcd"
    writer_universe = mda.Universe(str(topology))
    with mda.Writer(str(trajectory), total) as writer:
        for positions in frames:
            writer_universe.atoms.positions = positions
            writer_universe.dimensions = [box, box, box, 90.0, 90.0, 90.0]
            writer.write(writer_universe.atoms)
    return topology, trajectory


def test_ligand_in_pocket_passes_when_it_stays(tmp_path):
    from verify_runs import ligand_in_pocket
    topology, trajectory = synthetic(tmp_path, ligand_offset=0.0)
    check = ligand_in_pocket(topology, trajectory, limit=5.0, stride=1)
    assert check.verdict == PASS, check.reason


def test_ligand_in_pocket_fails_when_it_leaves(tmp_path):
    from verify_runs import ligand_in_pocket
    topology, trajectory = synthetic(tmp_path, ligand_offset=40.0)
    check = ligand_in_pocket(topology, trajectory, limit=5.0, stride=1)
    assert check.verdict == FAIL
    assert check.value > 5.0


def test_ligand_in_pocket_skips_on_an_apo_run(tmp_path):
    """No ligand is a legitimate run, not a failure. Reporting it as FAIL would
    make every apo trajectory look broken."""
    from verify_runs import ligand_in_pocket
    topology, trajectory = synthetic(tmp_path)
    check = ligand_in_pocket(topology, trajectory, ligand="resname NOTHERE")
    assert check.verdict == SKIP
    assert "apo" in check.reason


def test_protein_whole_passes_on_an_intact_protein(tmp_path):
    from verify_runs import protein_whole
    topology, trajectory = synthetic(tmp_path, split=False)
    assert protein_whole(topology, trajectory, stride=1).verdict == PASS


def test_protein_whole_fails_on_a_split_protein(tmp_path):
    """ERRORS #295. The raw extent exceeds the box while the minimum image is
    small, and nothing in MDAnalysis raises."""
    from verify_runs import protein_whole
    topology, trajectory = synthetic(tmp_path, split=True)
    check = protein_whole(topology, trajectory, stride=1)
    assert check.verdict == FAIL
    assert check.value > 40.0


def test_frames_distinct_passes_on_a_moving_trajectory(tmp_path):
    from verify_runs import frames_distinct
    topology, trajectory = synthetic(tmp_path)
    assert frames_distinct(topology, trajectory).verdict == PASS


def test_frames_distinct_fails_on_a_stalled_writer(tmp_path):
    from verify_runs import frames_distinct
    topology, trajectory = synthetic(tmp_path, n_frames=10, freeze_from=4)
    check = frames_distinct(topology, trajectory)
    assert check.verdict == FAIL
    assert check.value >= 5


def test_frames_complete_fails_on_a_truncated_run(tmp_path):
    from verify_runs import frames_complete
    topology, trajectory = synthetic(tmp_path, n_frames=10)
    (tmp_path / "receipt.json").write_text(json.dumps({"n_frames": 100}))
    check = frames_complete(tmp_path, topology, trajectory)
    assert check.verdict == FAIL
    assert check.value == 10.0


def test_frames_complete_passes_when_the_receipt_agrees(tmp_path):
    from verify_runs import frames_complete
    topology, trajectory = synthetic(tmp_path, n_frames=10)
    (tmp_path / "receipt.json").write_text(json.dumps({"n_frames": 10}))
    assert frames_complete(tmp_path, topology, trajectory).verdict == PASS
