"""Known answers for md_water.py, each two-sided."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import md_water as mw  # noqa: E402


def test_kabsch_recovers_a_rotation_and_translation():
    rng = np.random.default_rng(0)
    Y = rng.normal(size=(30, 3)) * 5
    a = 0.4
    Rz = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    X = Y @ Rz.T + [3, -2, 7]
    R, mx, my = mw.kabsch(X, Y)
    assert np.allclose((X - mx) @ R + my, Y, atol=1e-8)
    back = (Y - my) @ R.T + mx
    assert np.allclose(back, X, atol=1e-8)


def test_static_water_stays_and_a_leaving_one_does_not():
    disp = np.zeros((10, 2))
    disp[5:, 1] = 3.0
    stay, rmsd = mw.stay_and_rmsd(disp)
    assert stay[0] == 1.0 and rmsd[0] == 0.0
    assert stay[1] == 0.5 and np.isclose(rmsd[1], np.sqrt(4.5))


def test_occupancy_counts_any_molecule_and_uses_the_minimum_image():
    box = np.array([20.0, 20.0, 20.0])
    pts = np.array([[0.5, 10, 10], [10, 10, 10]])
    water = np.array([[19.8, 10, 10]])          # 0.7 A from the first point across the boundary
    assert list(mw.occupancy(pts, water, box)) == [1.0, 0.0]
    assert list(mw.occupancy(pts, np.array([[10, 10, 11.5]]), box)) == [0.0, 0.0]


def test_random_points_are_accessible_and_inside_the_sphere():
    rng = np.random.default_rng(1)
    centre = np.array([5.0, 5.0, 5.0])
    protein = centre + np.array([[0, 0, 0], [3, 0, 0]])
    p = mw.random_points(centre, protein, 200, rng)
    assert len(p) == 200
    assert (np.linalg.norm(p - centre, axis=1) <= mw.RADIUS + 1e-9).all()
    d = np.linalg.norm(p[:, None] - protein[None], axis=2).min(axis=1)
    assert (d > mw.ACCESS).all()
