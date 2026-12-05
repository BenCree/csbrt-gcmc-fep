"""Two-sided fixtures for the F1 scorer: known-good passes, known-bad fails, degenerate returns NaN.

Written with scripts/compute_f1.py and before its first run on the real tables.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
sys.path.insert(0, "/home/ben/code/projects/water-network/gcmc-miel/water_placement")
import compute_f1 as c  # noqa: E402
import placement  # noqa: E402

CUT = 1.4


def waters(n, spacing=5.0):
    return np.array([[i * spacing, 0.0, 0.0] for i in range(n)], float)


def test_perfect_predictor_scores_one():
    w = waters(5)
    r = c.counts(w, w, CUT)
    assert (r["tp"], r["fp"], r["fn"]) == (5, 0, 0)
    assert r["f1"] == 1.0 and r["precision"] == 1.0 and r["recall"] == 1.0


def test_known_bad_predictor_scores_zero():
    w = waters(4)
    far = w + np.array([0.0, 20.0, 0.0])
    r = c.counts(far, w, CUT)
    assert (r["tp"], r["fp"], r["fn"]) == (0, 4, 4)
    assert r["f1"] == 0.0


def test_exact_counts_and_f1():
    w = waters(4)
    pred = np.vstack([w[0], w[1] + [0.5, 0, 0], [[50.0, 0.0, 0.0]]])  # 2 hits, 1 miss
    r = c.counts(pred, w, CUT)
    assert (r["tp"], r["fp"], r["fn"]) == (2, 1, 2)
    assert r["f1"] == pytest.approx(4 / 7)
    assert r["precision"] == pytest.approx(2 / 3) and r["recall"] == pytest.approx(0.5)


def test_one_site_covering_two_waters_counts_one_tp_but_any_within_counts_both():
    w = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
    site = np.array([[1.0, 0.0, 0.0]])  # 1.0 A from both
    r = c.counts(site, w, CUT)
    assert r["tp"] == 1 and r["fn"] == 1
    assert c.any_within_recall(w, site, CUT) == 1.0
    assert r["recall"] < c.any_within_recall(w, site, CUT)  # the K2 inequality is strict here, never reversed


def test_duplicate_sites_on_one_water_cost_a_false_positive():
    w = np.array([[0.0, 0.0, 0.0]])
    pred = np.array([[0.3, 0.0, 0.0], [-0.4, 0.0, 0.0]])
    r = c.counts(pred, w, CUT)
    assert (r["tp"], r["fp"], r["fn"]) == (1, 1, 0)
    assert r["f1"] == pytest.approx(2 / 3)


def test_matching_maximises_matches_not_greedy_nearest():
    # p0 is nearest to w0 (0.9 A) but also reaches w1 (1.1 A); p1 reaches only w0 (0.4 A).
    # A greedy nearest-first rule pairs p1-w0 then p0-w1 here, but pairs p0-w0 first when p0 is
    # the closer one and strands p1: the optimal assignment finds both matches either way.
    w = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
    pred = np.array([[0.9, 0.0, 0.0], [-0.4, 0.0, 0.0]])
    assert c.match_one_to_one(pred, w, CUT) == 2
    # a case with only one possible match: the second point reaches nothing
    pred_far = np.array([[0.9, 0.0, 0.0], [10.0, 0.0, 0.0]])
    assert c.match_one_to_one(pred_far, w, CUT) == 1
    # and a case where the closest pairing blocks the second match: w0-p0 0.5 A, w1-p0 1.3 A, w0-p1 1.4 A
    w2 = np.array([[0.0, 0.0, 0.0], [1.8, 0.0, 0.0]])
    pred2 = np.array([[0.5, 0.0, 0.0], [-1.4, 0.0, 0.0]])
    assert c.match_one_to_one(pred2, w2, CUT) == 2  # p0 serves w1 (1.3), p1 serves w0 (1.4): optimal beats nearest-first


def test_no_predictions_gives_zero_f1_not_nan():
    r = c.counts(np.zeros((0, 3)), waters(3), CUT)
    assert r["tp"] == 0 and r["f1"] == 0.0
    assert np.isnan(r["precision"])  # undefined with no predicted points, and reported as such


def test_no_crystal_waters_is_nan_everywhere():
    r = c.counts(waters(3), np.zeros((0, 3)), CUT)
    assert all(np.isnan(v) for v in r.values())


def test_ligand_filter_drops_only_points_inside_the_clearance():
    lig = np.array([[0.0, 0.0, 0.0]])
    pts = np.array([[1.0, 0, 0], [2.59, 0, 0], [2.6, 0, 0], [5.0, 0, 0]])
    kept = c.drop_near_ligand(pts, lig, 2.6)
    assert kept.shape[0] == 2 and kept[:, 0].min() == pytest.approx(2.6)


def test_random_control_is_neutral_on_an_empty_protein():
    # 6 deposited waters, 6 random points in an 8 A sphere with no protein: chance F1 must be small
    rng = np.random.default_rng(1)
    centre = np.zeros(3)
    crystal = placement.accessible_points(centre, np.zeros((0, 3)), 6, rng)
    f = [c.counts(placement.accessible_points(centre, np.zeros((0, 3)), 6, rng), crystal, CUT)["f1"] for _ in range(300)]
    assert np.mean(f) < 0.15
    # and the same scorer on the waters themselves is exactly 1: the random baseline is not floored by a bug
    assert c.counts(crystal, crystal, CUT)["f1"] == 1.0


def test_hungarian_does_not_exceed_any_within_recall():
    rng = np.random.default_rng(2)
    for _ in range(50):
        w = rng.uniform(-6, 6, (8, 3))
        p = rng.uniform(-6, 6, (8, 3))
        assert c.counts(p, w, CUT)["recall"] <= c.any_within_recall(w, p, CUT) + 1e-12
