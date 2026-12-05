import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import classify as c  # noqa: E402


def test_perfect_prediction_scores_one_everywhere():
    t = np.array([1, 0, 1, 0, 0], bool)
    s = c.scores(c.cells(t, t))
    assert s["f1"] == 1.0 and s["mcc"] == pytest.approx(1.0) and s["accuracy"] == 1.0


def test_inverted_prediction_is_the_known_bad_case():
    t = np.array([1, 0, 1, 0, 0], bool)
    s = c.scores(c.cells(~t, t))
    assert s["f1"] == 0.0 and s["mcc"] == pytest.approx(-1.0)


def test_exact_counts():
    pred = np.array([1, 1, 0, 0, 1, 0], bool)
    truth = np.array([1, 0, 1, 0, 0, 0], bool)
    cl = c.cells(pred, truth)
    assert cl == dict(tp=1, fp=2, fn=1, tn=2)
    assert c.scores(cl)["f1"] == pytest.approx(2 / 5)


def test_all_positive_standard_matches_the_closed_form():
    truth = np.array([1, 0, 0, 0], bool)
    p = truth.mean()
    f = c.scores(c.cells(np.ones(4, bool), truth))["f1"]
    assert f == pytest.approx(2 * p / (1 + p))


def test_permutation_null_is_neutral_for_an_uninformative_predictor():
    rng = np.random.default_rng(0)
    truth = rng.random(200) < 0.3
    pred = rng.random(200) < 0.3  # independent of the truth
    real = c.scores(c.cells(pred, truth))["f1"]
    null = c.null_f1(pred, truth, 300, np.random.default_rng(1))
    assert abs(real - null) < 0.12  # an independent predictor sits at the null, not above it


def test_permutation_null_is_far_below_a_real_predictor():
    truth = np.array([1] * 30 + [0] * 70, bool)
    assert c.scores(c.cells(truth, truth))["f1"] > c.null_f1(truth, truth, 300, np.random.default_rng(2)) + 0.5


def test_degenerate_no_positive_predictions_gives_zero_f1_and_zero_mcc():
    truth = np.array([1, 0, 1], bool)
    s = c.scores(c.cells(np.zeros(3, bool), truth))
    assert s["f1"] == 0.0 and s["mcc"] == 0.0 and np.isnan(s["precision"])
