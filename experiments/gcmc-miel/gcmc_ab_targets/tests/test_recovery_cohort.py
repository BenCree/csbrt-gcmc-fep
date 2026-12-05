"""Tests for scripts/recovery_cohort.py, written as the script was written.

Two-sided per estimator: a known-good case it must pass and a known-bad case it must fail. A
perfect placer recovers everything, a placer that misses recovers nothing, and the degenerate
cohort returns an interval that resolves nothing rather than a number that looks decisive.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import recovery_cohort as rc  # noqa: E402


# ------------------------------------------------------------------ the exact interval
def test_lower_bound_at_n_of_n_is_the_closed_form():
    """KNOWN ANSWER. The two-sided exact lower bound at n of n is 0.025 ** (1 / n)."""
    for n in (1, 2, 3, 5, 6, 9, 10, 40):
        lo, hi = rc.clopper_pearson(n, n)
        assert hi == 1.0
        assert lo == pytest.approx(0.025 ** (1.0 / n), abs=1e-9)


def test_six_of_six_clears_the_half_bar_and_five_of_five_does_not():
    """The cohort answer this experiment returns, checked against the function that decides it."""
    assert rc.clopper_pearson(5, 5)[0] < 0.5
    assert rc.clopper_pearson(6, 6)[0] >= 0.5


def test_nine_is_the_one_sided_bound_not_the_two_sided_one():
    """KNOWN BAD. gcmc_water_retention's C1 quotes 0.717 at nine, which is the ONE-sided bound."""
    assert rc.clopper_pearson(9, 9)[0] == pytest.approx(0.025 ** (1 / 9), abs=1e-9)
    assert rc.clopper_pearson(9, 9)[0] != pytest.approx(0.717, abs=1e-3)
    assert 0.05 ** (1 / 9) == pytest.approx(0.717, abs=1e-3)


def test_one_unit_resolves_nothing():
    """DEGENERATE CASE. One water gives an interval 0.975 wide, whatever it did."""
    lo, hi = rc.clopper_pearson(1, 1)
    assert hi - lo == pytest.approx(0.975, abs=1e-9)
    lo0, hi0 = rc.clopper_pearson(0, 1)
    assert lo0 == 0.0 and hi0 == pytest.approx(0.975, abs=1e-9)


# ------------------------------------------------------------------ the geometric standard
def test_geometric_expectation_is_zero_at_no_points_and_rises_with_count():
    assert rc.geometric_expectation(0, 8.0) == 0.0
    a, b = rc.geometric_expectation(10, 8.0), rc.geometric_expectation(100, 8.0)
    assert 0.0 < a < b < 1.0
    # One point in an 8 A sphere covers (1.5 / 8) ** 3 of its volume.
    assert rc.geometric_expectation(1, 8.0) == pytest.approx((1.5 / 8.0) ** 3, abs=1e-12)


# ------------------------------------------------------------------ the control
def test_a_control_that_must_find_the_water_does_and_one_that_cannot_does_not():
    """Two-sided. A huge cloud in a tiny sphere recovers the water at its centre; a cloud in a
    sphere the water is nowhere near recovers nothing."""
    centre = np.zeros(3)
    crystal = np.zeros((1, 3))
    rng = np.random.default_rng(0)
    mean, lo, hi, per_water, _sem = rc.control_rates(crystal, centre, np.zeros((0, 3)), 200, 2.0, 20, rng)
    assert mean == 1.0 and lo == 1.0 and hi == 1.0 and per_water[0] == 1.0

    far = np.array([[100.0, 0.0, 0.0]])
    mean2, _, _, pw2, _ = rc.control_rates(far, centre, np.zeros((0, 3)), 200, 2.0, 20,
                                        np.random.default_rng(0))
    assert mean2 == 0.0 and pw2[0] == 0.0


def test_an_arm_of_no_points_recovers_nothing_exactly():
    """KNOWN ANSWER, the degenerate control K6. An empty point set recovers nothing, and that is
    0 and not NaN: there are waters, the arm simply placed nothing near them."""
    mean, lo, hi, per_water, _sem = rc.control_rates(np.zeros((1, 3)), np.zeros(3), np.zeros((0, 3)),
                                               0, 8.0, 5, np.random.default_rng(0))
    assert mean == 0.0 and lo == 0.0 and hi == 0.0 and per_water[0] == 0.0


def test_zero_point_arm_is_in_the_table_and_out_of_the_cohort_bars():
    recovery = pd.DataFrame({"water": ["HOH001"], "x": [0.0], "y": [0.0], "z": [0.0],
                             "recovered": [1], "recovered_occ20": [1], "recovered_occ50": [0]})
    rows = rc.arm_rows("t", recovery, {"gcmc_all_sites": 20, "gcmc_occ_ge_0.2": 5,
                                       "gcmc_occ_ge_0.5": 2}, np.zeros(3), np.zeros((0, 3)),
                       8.0, draws=3)
    zero = [r for r in rows if r["arm"] == "zero_point_control"]
    assert len(zero) == 1
    assert zero[0]["n_points"] == 0 and zero[0]["k_recovered"] == 0
    assert zero[0]["control_rate_mean"] == 0.0
    m = rc.minimum_rows(rc.sweep_rows(), pd.DataFrame(rows))
    assert not any(b.startswith("control_t_zero_point") for b in m.bar)


def test_no_deposited_water_gives_nan_not_zero():
    """An absent label is missing, not a failure: a rate over no waters is not zero."""
    mean, lo, hi, per_water, _sem = rc.control_rates(np.zeros((0, 3)), np.zeros(3), np.zeros((0, 3)),
                                               10, 8.0, 5, np.random.default_rng(0))
    assert np.isnan(mean) and np.isnan(lo) and np.isnan(hi) and len(per_water) == 0


# ------------------------------------------------------------------ the sweep
def test_sweep_lower_bound_is_monotone_in_cohort_size_at_a_fixed_rate():
    sweep = rc.sweep_rows()
    g = sweep[sweep.assumed_rate == 1.0].sort_values("cohort_size")
    assert (g.cp_lo.diff().dropna() > 0).all()


def test_sweep_closed_form_column_is_only_set_at_n_of_n():
    sweep = rc.sweep_rows()
    perfect = sweep[sweep.assumed_rate == 1.0]
    assert perfect.cp_lo_closed_form.notna().all()
    assert np.allclose(perfect.cp_lo, perfect.cp_lo_closed_form, atol=1e-6)
    half = sweep[(sweep.assumed_rate == 0.5) & (sweep.k_recovered < sweep.cohort_size)]
    assert half.cp_lo_closed_form.isna().all()


def test_minimum_cohort_is_six_at_a_perfect_rate_and_unreachable_at_a_low_one():
    sweep = rc.sweep_rows()
    controls = pd.DataFrame([{"target": "t", "arm": "gcmc_occ_ge_0.5", "n_points": 6,
                              "n_waters": 3, "control_rate_mean": 0.135}])
    m = rc.minimum_rows(sweep, controls)
    half = m[m.bar == "half_bar"].set_index("assumed_rate").min_cohort_size
    assert half[1.0] == 6
    # A true rate of 0.4 can never put the whole interval above 0.5, at any cohort size.
    assert half[0.4] == -1


def test_arm_rows_reads_the_indicator_columns_and_pairs_the_control():
    recovery = pd.DataFrame({
        "water": ["HOH001", "HOH002"],
        "x": [0.0, 0.5], "y": [0.0, 0.0], "z": [0.0, 0.0],
        "recovered": [1, 1], "recovered_occ20": [1, 0], "recovered_occ50": [0, 0]})
    rows = rc.arm_rows("t", recovery, {"gcmc_all_sites": 50, "gcmc_occ_ge_0.2": 10,
                                       "gcmc_occ_ge_0.5": 4}, np.zeros(3),
                       np.zeros((0, 3)), 8.0, draws=5)
    by_arm = {r["arm"]: r for r in rows}
    assert by_arm["gcmc_all_sites"]["k_recovered"] == 2
    assert by_arm["gcmc_occ_ge_0.2"]["k_recovered"] == 1
    assert by_arm["gcmc_occ_ge_0.5"]["k_recovered"] == 0
    assert by_arm["gcmc_all_sites"]["rate"] == 1.0
    # 2 of 2 is [0.158, 1.0] exactly, which is not a zero-width interval.
    assert by_arm["gcmc_all_sites"]["cp_lo"] == pytest.approx(0.025 ** 0.5, abs=1e-5)
    assert by_arm["gcmc_all_sites"]["cp_hi"] == 1.0
    # The control is count-matched, so the three arms draw different numbers of points.
    assert by_arm["gcmc_all_sites"]["n_points"] == 50
    assert by_arm["gcmc_occ_ge_0.5"]["n_points"] == 4
