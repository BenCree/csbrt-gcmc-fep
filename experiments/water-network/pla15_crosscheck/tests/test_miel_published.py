"""miel's published PLA15 metrics, as a known answer for our own metric code.

`miel_benchmarking` publishes both the per-system table
(`pla15_orbmol_v2_vs_reference.csv`) and the metrics computed from it
(`pla15_orbmol_v2_metrics.txt`). Running our estimators over their table must
reproduce their numbers. If it does not, our metrics and theirs are different
quantities and every comparison between the two projects is confounded before
it starts.

IT ALREADY CAUGHT ONE. Six of the seven match to six decimal places. The seventh
is R squared, and the difference is not rounding:

    miel published            0.827431
    Pearson r squared         0.915973
    1 - SS_res / SS_tot       0.827431

They report the COEFFICIENT OF DETERMINATION, which penalises a systematic
offset, while `analyse.py` reported Pearson squared, which does not. With a bias
of -17.3 kcal/mol those differ by 0.09, and the gap IS the bias. Reporting one
against the other would have credited their scorer with accuracy it does not
claim. Both are computed now and both are named.
"""

import csv
import math
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
TABLE = HERE.parent / "data" / "reference_and_orb.csv"

#: Verbatim from `miel_benchmarking/benchmarks/pla15/pla15_orbmol_v2_metrics.txt`,
#: OrbMol-v2 with fake-neutral charge conditioning, N = 15.
PUBLISHED = {
    "n": 15,
    "rmse": 27.543287,
    "mae": 23.279376,
    "bias": -17.335240,
    "r2_coefficient_of_determination": 0.827431,
    "pearson": 0.957065,
    "spearman": 0.885714,
    "kendall": 0.733333,
}


def _load():
    rows = list(csv.DictReader(open(TABLE, newline="")))
    pred = np.array([float(r["orb_energy_kcal_mol"]) for r in rows])
    ref = np.array([float(r["reference_energy_kcal_mol"]) for r in rows])
    return pred, ref


def _spearman(a, b):
    ra = np.argsort(np.argsort(a)).astype(float)
    rb = np.argsort(np.argsort(b)).astype(float)
    ra -= ra.mean(); rb -= rb.mean()
    return float(ra @ rb / math.sqrt((ra @ ra) * (rb @ rb)))


def _kendall(a, b):
    n = len(a)
    c = sum(np.sign(a[i] - a[j]) * np.sign(b[i] - b[j])
            for i, j in combinations(range(n), 2))
    return float(c / (n * (n - 1) / 2))


def test_the_table_is_the_one_they_published():
    pred, ref = _load()
    assert len(pred) == PUBLISHED["n"], (
        "the staged table has a different number of systems from the one the "
        "published metrics were computed on")


@pytest.mark.parametrize("name", ["rmse", "mae", "bias"])
def test_absolute_error_metrics_match(name):
    pred, ref = _load()
    d = pred - ref
    got = {"rmse": float(np.sqrt((d ** 2).mean())),
           "mae": float(np.abs(d).mean()),
           "bias": float(d.mean())}[name]
    assert got == pytest.approx(PUBLISHED[name], abs=1e-5), (
        f"{name}: ours {got}, theirs {PUBLISHED[name]}")


@pytest.mark.parametrize("name,fn", [
    ("pearson", lambda p, r: float(np.corrcoef(p, r)[0, 1])),
    ("spearman", _spearman),
    ("kendall", _kendall),
])
def test_correlation_metrics_match(name, fn):
    pred, ref = _load()
    assert fn(pred, ref) == pytest.approx(PUBLISHED[name], abs=1e-5), (
        f"{name} disagrees with the published value")


def test_r2_is_the_coefficient_of_determination_not_pearson_squared():
    """The one that differed, pinned so it cannot drift back.

    This is a known-bad and known-good in one: the coefficient of determination
    must match theirs, and Pearson squared must NOT, because if the two ever
    agree on this data the bias has vanished and the table is not the one the
    published number describes.
    """
    pred, ref = _load()
    coeff = float(1 - ((ref - pred) ** 2).sum() / ((ref - ref.mean()) ** 2).sum())
    pearson_sq = float(np.corrcoef(pred, ref)[0, 1]) ** 2

    assert coeff == pytest.approx(
        PUBLISHED["r2_coefficient_of_determination"], abs=1e-5), (
        "their R squared is 1 - SS_res/SS_tot and ours must match it")
    assert abs(pearson_sq - coeff) > 0.05, (
        "Pearson squared and the coefficient of determination agree here, which "
        "on a prediction biased by -17.3 kcal/mol they should not. Either the "
        "table changed or the bias is gone.")
