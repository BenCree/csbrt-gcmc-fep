"""Two-sided fixtures for the burial count, the matching pairs and the occupancy sweep."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
sys.path.insert(0, "/home/ben/code/projects/water-network/gcmc-miel/water_placement")
import compute_burial as b  # noqa: E402
import compute_f1 as c  # noqa: E402


def test_burial_counts_atoms_inside_the_radius_inclusive():
    prot = np.array([[1.0, 0, 0], [4.5, 0, 0], [4.6, 0, 0], [10.0, 0, 0]])
    assert b.burial(np.zeros((1, 3)), prot, 4.5).tolist() == [2]
    assert b.burial(np.zeros((1, 3)), prot, 5.0).tolist() == [3]


def test_a_larger_radius_never_counts_fewer_atoms():
    rng = np.random.default_rng(0)
    prot = rng.uniform(-10, 10, (300, 3))
    pts = rng.uniform(-5, 5, (40, 3))
    assert (b.burial(pts, prot, 5.0) >= b.burial(pts, prot, 4.5)).all()


def test_burial_of_an_empty_pocket_is_zero_and_of_a_crowded_one_is_large():
    pts = np.zeros((1, 3))
    assert b.burial(pts, np.zeros((0, 3)), 4.5).tolist() == [0]
    crowd = np.random.default_rng(1).normal(0, 1.0, (200, 3))
    assert b.burial(pts, crowd, 4.5)[0] > 150


def test_pairs_agree_with_the_counted_matches_on_random_inputs():
    rng = np.random.default_rng(3)
    for _ in range(60):
        w = rng.uniform(-5, 5, (7, 3))
        p = rng.uniform(-5, 5, (9, 3))
        pairs = b.match_pairs(p, w, 1.4)
        assert len(pairs) == c.match_one_to_one(p, w, 1.4)
        assert len({i for i, _ in pairs}) == len(pairs) and len({j for _, j in pairs}) == len(pairs)  # one to one
        assert all(np.linalg.norm(p[i] - w[j]) <= 1.4 for i, j in pairs)


def test_known_bad_pairs_are_empty_and_perfect_pairs_are_the_identity():
    w = np.array([[0.0, 0, 0], [5.0, 0, 0], [10.0, 0, 0]])
    assert b.match_pairs(w + 30.0, w, 1.4) == []
    assert sorted(b.match_pairs(w, w, 1.4)) == [(0, 0), (1, 1), (2, 2)]


def test_sweep_counts_fall_and_a_threshold_above_every_site_gives_zero_f1():
    crystal = np.array([[0.0, 0, 0], [5.0, 0, 0]])
    sites = np.array([[0.1, 0, 0, 0.95], [5.1, 0, 0, 0.4], [20.0, 0, 0, 0.9], [30.0, 0, 0, 0.25]])
    ns = [b.f1_at(sites, crystal, t, 1.4)[1] for t in b.THRESHOLDS]
    assert ns == sorted(ns, reverse=True)
    f_lo, n_lo = b.f1_at(sites, crystal, 0.2, 1.4)
    f_hi, n_hi = b.f1_at(sites, crystal, 0.9, 1.4)
    assert n_lo == 4 and n_hi == 2
    assert f_lo == pytest.approx(2 * 2 / (2 * 2 + 2 + 0))  # TP 2, FP 2, FN 0
    assert f_hi == pytest.approx(2 * 1 / (2 * 1 + 1 + 1))  # TP 1, FP 1, FN 1: stricter lost one water and one false site
    assert b.f1_at(sites, crystal, 1.0, 1.4)[0] == 0.0 and b.f1_at(sites, crystal, 1.0, 1.4)[1] == 0
