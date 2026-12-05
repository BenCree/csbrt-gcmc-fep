"""Known answers for placement.py: each estimator fails on a known-bad case and
passes on a known-good one, the controls are neutral, and a receptor with no
deposited water returns NaN rather than a number."""
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import placement as pl  # noqa: E402


def test_recall_perfect_and_absent():
    crystal = np.array([[0, 0, 0], [5, 0, 0]], float)
    assert pl.recall(crystal, crystal, 1.4) == 1.0
    assert pl.recall(crystal, crystal + [0, 0, 1.5], 1.4) == 0.0
    assert pl.recall(crystal, crystal[:1] + [1.0, 0, 0], 1.4) == 0.5


def test_recall_without_crystal_waters_is_nan_not_zero():
    assert math.isnan(pl.recall(np.zeros((0, 3)), np.ones((4, 3)), 1.4))


def test_nearest_empty_reference_is_nan():
    assert np.isnan(pl.nearest(np.ones((3, 3)), np.zeros((0, 3)))).all()


def test_random_points_respect_sphere_and_clearance():
    rng = np.random.default_rng(0)
    centre = np.array([10.0, -3.0, 2.0])
    protein = centre + np.array([[0, 0, 0], [3, 0, 0]], float)
    p = pl.accessible_points(centre, protein, 500, rng)
    assert len(p) == 500
    assert (np.linalg.norm(p - centre, axis=1) <= pl.RADIUS + 1e-9).all()
    assert (pl.nearest(p, protein) > pl.ACCESSIBLE).all()


def test_random_control_matches_the_analytic_chance_rate():
    # one crystal water at the centre, no protein: P(hit) = 1 - (1 - (r/R)^3)^n
    rng = np.random.default_rng(1)
    centre = np.zeros(3)
    n, r = 10, 1.4
    hits = [pl.recall(centre[None], pl.accessible_points(centre, np.zeros((0, 3)), n, rng), r)
            for _ in range(4000)]
    expect = 1 - (1 - (r / pl.RADIUS) ** 3) ** n
    assert abs(np.mean(hits) - expect) < 0.01


def test_polar_standard_sits_in_hydrogen_bond_range():
    centre = np.zeros(3)
    polar = np.array([[0.0, 0.0, 0.0]])
    p = pl.polar_standard(centre, polar, polar, 1)
    d = np.linalg.norm(p[0])
    assert pl.HB_MIN <= d <= pl.HB_MAX


def test_polar_standard_respects_separation_and_count():
    centre = np.zeros(3)
    polar = np.array([[0.0, 0.0, 0.0], [4.0, 0.0, 0.0]])
    p = pl.polar_standard(centre, polar, polar, 5)
    assert len(p) == 5
    d = np.linalg.norm(p[:, None] - p[None], axis=2) + np.eye(5) * 99
    assert d.min() >= pl.ACCESSIBLE - 1e-9


def test_frame_check_catches_a_shifted_frame():
    centre = np.array([1.0, 2.0, 3.0])
    xyz = centre + np.array([[1.0, 0, 0], [0, 2.0, 0]])
    sites = pd.DataFrame(dict(x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2], dist_to_centre=[1.0, 2.0]))
    assert pl.frame_ok(sites, centre)[0]
    assert not pl.frame_ok(sites, centre + [0.5, 0, 0])[0]


def test_sign_test():
    assert pl.sign_test(14, 0) == pytest.approx(2 / 2 ** 14)
    assert pl.sign_test(5, 5) == 1.0
    assert math.isnan(pl.sign_test(0, 0))


def test_sdf_heavy_drops_hydrogens(tmp_path):
    sdf = tmp_path / "l.sdf"
    sdf.write_text("x\n  t\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n"
                   "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
                   "    1.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
                   "    0.0000    1.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0\n"
                   "  1  2  1  0\n  1  3  1  0\nM  END\n$$$$\n")
    xyz, el = pl.sdf_heavy(sdf)
    assert el == ["C", "O"] and xyz.shape == (2, 3)


def test_sites_pdb_carries_occupancy_in_the_b_factor():
    s = pd.DataFrame(dict(x=[1.0, 2.0], y=[0.0, 0.0], z=[0.0, 0.0], occupancy=[0.87, 0.25]))
    atoms = pl.read_pdb_atoms_from_text(pl.sites_pdb(s))
    assert list(atoms.b) == [0.87, 0.25]
    assert (atoms.resn == "HOH").all() and (atoms.name == "O").all()


def test_inspection_script_names_every_file_it_loads():
    import inspect_structures as ins
    text = ins.pml("2XB8", ["free", "frozen"])
    for f in ("miel_original.pdb", "ours_receptor.pdb", "ligand_elements.pdb", "crystal_waters.pdb",
              "gcmc_free_sites.pdb", "gcmc_frozen_sites.pdb"):
        assert f"load {f}," in text
    assert "spectrum b" in text
