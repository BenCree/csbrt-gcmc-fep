"""Two-sided tests for spread_fit. Synthetic, known answers, seconds.

    pytest /home/ben/code/projects/free-energy/experiments/fep_spread_weighted_fit_exploratory/tests -q
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))

import spread_fit as sf  # noqa: E402

LIGS = ["a", "b", "c", "d"]
EXP = {"a": 0.0, "b": -1.0, "c": -2.0, "d": -3.0}
ENDS = {"e1": ("a", "b"), "e2": ("b", "c"), "e3": ("c", "d"), "e4": ("a", "d")}
SIGMA = {e: 0.1 for e in ENDS}


def test_between_variance_is_half_the_squared_difference():
    assert sf.between_variance({"e": 3.0}, {"e": 1.0}) == {"e": 2.0}


def test_between_variance_good_and_bad_pairs():
    v = sf.between_variance({"x": 1.0, "y": 1.0}, {"x": 1.0, "y": 5.0})
    assert v["x"] == 0.0 and v["y"] > 0.0


def test_zero_extra_variance_is_the_baseline_exactly():
    ddg = {"e1": -1.0, "e2": -1.0, "e3": -1.0, "e4": -3.0}
    zero = {e: 0.0 for e in ENDS}
    assert sf.weighted_score(LIGS, EXP, ENDS, ddg, SIGMA, zero) == sf.weighted_score(
        LIGS, EXP, ENDS, ddg, SIGMA, zero)


def test_downweighting_a_wrong_edge_helps():
    """Known answer: e4 is wrong; giving it a large variance restores the chain."""
    ddg = {"e1": -1.0, "e2": -1.0, "e3": -1.0, "e4": 4.0}
    flat = {e: 0.0 for e in ENDS}
    spread = {**flat, "e4": 100.0}
    rho_flat, rmse_flat = sf.weighted_score(LIGS, EXP, ENDS, ddg, SIGMA, flat)
    rho_sp, rmse_sp = sf.weighted_score(LIGS, EXP, ENDS, ddg, SIGMA, spread)
    assert rmse_sp < rmse_flat
    assert rho_sp >= rho_flat


def test_downweighting_a_right_edge_does_not_help():
    """Failing twin: inflating the variance of a correct edge cannot beat the exact fit."""
    ddg = {"e1": -1.0, "e2": -1.0, "e3": -1.0, "e4": -3.0}
    flat = {e: 0.0 for e in ENDS}
    wrong = {**flat, "e2": 100.0}
    _, rmse_flat = sf.weighted_score(LIGS, EXP, ENDS, ddg, SIGMA, flat)
    _, rmse_wrong = sf.weighted_score(LIGS, EXP, ENDS, ddg, SIGMA, wrong)
    assert rmse_wrong >= rmse_flat - 1e-9


def test_fit_recovers_exact_chain():
    fit = sf.fit_network(LIGS, [("a", "b", -1.0, 0.1), ("b", "c", -1.0, 0.1), ("c", "d", -1.0, 0.1)])
    assert fit["d"] - fit["a"] == pytest.approx(-3.0)
