"""Two-sided tests for filter_network. Synthetic, known answers, seconds.

    pytest /home/ben/code/projects/free-energy/experiments/fep_edge_filter_retrospective/tests -q
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))

import filter_network as fn  # noqa: E402

LIGS = ["a", "b", "c", "d"]
EXP = {"a": 0.0, "b": -1.0, "c": -2.0, "d": -3.0}


def chain(noise=0.0):
    return [("a", "b", -1.0, 0.1), ("b", "c", -1.0, 0.1), ("c", "d", -1.0 + noise, 0.1)]


def test_fit_recovers_exact_chain():
    fit = fn.fit_network(LIGS, chain())
    assert fit["d"] - fit["a"] == pytest.approx(-3.0)
    assert sum(fit.values()) == pytest.approx(0.0)


def test_fit_weights_the_tighter_edge():
    edges = [("a", "b", -1.0, 0.01), ("a", "b", -3.0, 10.0)]
    fit = fn.fit_network(["a", "b"], edges)
    assert fit["b"] - fit["a"] == pytest.approx(-1.0, abs=1e-3)


def test_perfect_fit_scores_rho_one_rmse_zero():
    rho, rmse = fn.evaluate(chain(), LIGS, EXP, set(LIGS))
    assert rho == pytest.approx(1.0)
    assert rmse == pytest.approx(0.0, abs=1e-9)


def test_reversed_experiment_scores_rho_minus_one():
    rho, _ = fn.evaluate(chain(), LIGS, {k: -v for k, v in EXP.items()}, set(LIGS))
    assert rho == pytest.approx(-1.0)


def test_components_splits_a_broken_network():
    parts = fn.components(LIGS, [("a", "b"), ("c", "d")])
    assert [sorted(p) for p in parts] == [["a", "b"], ["c", "d"]]


def test_is_connected_good_and_bad():
    assert fn.is_connected(set(LIGS), [("a", "b"), ("b", "c"), ("c", "d")])
    assert not fn.is_connected(set(LIGS), [("a", "b"), ("c", "d")])


def test_outlier_edge_removal_improves_the_score():
    """Known answer: a cycle with one wildly wrong edge; dropping it restores rho 1."""
    edges = chain() + [("a", "d", 5.0, 0.1)]
    bad_rho, _ = fn.evaluate(edges, LIGS, EXP, set(LIGS))
    good_rho, _ = fn.evaluate(chain(), LIGS, EXP, set(LIGS))
    assert good_rho > bad_rho


def test_removing_a_good_edge_does_not_help():
    """The failing twin: dropping an edge that was right cannot beat the full fit."""
    full, _ = fn.evaluate(chain() + [("a", "d", -3.0, 0.1)], LIGS, EXP, set(LIGS))
    cut, _ = fn.evaluate(chain(), LIGS, EXP, set(LIGS))
    assert cut <= full + 1e-12
