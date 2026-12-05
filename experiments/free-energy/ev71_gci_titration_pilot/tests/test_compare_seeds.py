"""Unit tests for ev71_gci_titration_pilot/scripts/compare_seeds.py."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import compare_seeds as cs

S1 = {-30.0: 0.0, -20.0: 0.5, -10.0: 2.0, -4.0: 2.0}


def test_identical_seeds_have_zero_difference_and_no_falls():
    windows, pairs = cs.build(S1, dict(S1))
    assert [float(r["diff_s2_minus_s1"]) for r in windows] == [0.0] * 4
    assert [r["monotone_ok"] for r in pairs] == ["1", "1", "1"]
    assert [r["b"] for r in windows] == ["-30", "-20", "-10", "-4"]


def test_difference_is_second_minus_first_and_pooled_is_the_mean():
    s2 = {b: v + 0.4 for b, v in S1.items()}
    windows, _ = cs.build(S1, s2)
    assert all(float(r["diff_s2_minus_s1"]) == pytest.approx(0.4) for r in windows)
    assert float(windows[1]["pooled_mean_n"]) == pytest.approx(0.7)


def test_a_fall_in_the_pooled_curve_is_flagged_and_a_small_one_is_not():
    s1 = {-30.0: 0.0, -20.0: 2.0, -10.0: 1.0, -4.0: 0.95}
    _, pairs = cs.build(s1, dict(s1))
    # +2.0 ok, -1.0 falls, -0.05 is inside the 0.1 tolerance
    assert [r["monotone_ok"] for r in pairs] == ["1", "0", "1"]


def test_averaging_removes_a_fall_only_one_seed_has():
    s1 = {-30.0: 0.0, -20.0: 1.0, -10.0: 0.7, -4.0: 2.0}
    s2 = {-30.0: 0.0, -20.0: 1.0, -10.0: 1.3, -4.0: 2.0}
    _, pairs = cs.build(s1, s2)
    assert [r["monotone_ok"] for r in pairs] == ["1", "1", "1"]


def test_shuffle_keeps_the_values_and_is_deterministic():
    s2 = {-30.0: 0.1, -20.0: 0.6, -10.0: 1.9, -4.0: 2.1}
    a, _ = cs.build(S1, s2)
    b, _ = cs.build(S1, s2)
    sh = [float(r["tail_mean_n_s2_shuffled"]) for r in a]
    assert sorted(sh) == sorted(s2.values())
    assert sh == [float(r["tail_mean_n_s2_shuffled"]) for r in b]


def test_mismatched_ladders_are_refused():
    with pytest.raises(ValueError):
        cs.build(S1, {-30.0: 0.0})
