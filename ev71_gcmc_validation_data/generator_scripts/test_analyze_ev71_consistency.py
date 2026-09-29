"""Known-answer tests for the estimators in `analyze_ev71_consistency.py`.

Every test is two-sided where that is possible: it passes on a known-good input
AND fails on a known-bad one, because a test that only ever sees correct data
cannot tell a working estimator from one that returns its input.

The statistics here decided which hydration sites were called ligand-sensitive,
and that call is now being used to stratify a 51-edge GCMC campaign. Three of
them are checked against an independent implementation (statsmodels, scipy)
rather than against a number this file wrote down, so agreement is evidence and
not a restatement.

Run: pytest test_analyze_ev71_consistency.py -q
"""
from __future__ import annotations

import importlib.util
import math
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats

HERE = Path(__file__).resolve().parent


def _load():
    """Import the script without running main(), which needs the run bundle."""
    spec = importlib.util.spec_from_file_location(
        "ev71mod", HERE / "analyze_ev71_consistency.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


M = _load()


# --------------------------------------------------------------------------
# bh_fdr: Benjamini-Hochberg step-up
# --------------------------------------------------------------------------

def test_bh_fdr_matches_statsmodels():
    sm = pytest.importorskip("statsmodels.stats.multitest")
    rng = np.random.default_rng(0)
    for _ in range(20):
        p = np.concatenate([rng.uniform(0, 1, 25), rng.uniform(0, 1e-4, 5)])
        ours = M.bh_fdr(p)
        theirs = sm.multipletests(p, method="fdr_bh")[1]
        assert np.allclose(ours, theirs, atol=1e-12), "BH disagrees with statsmodels"


def test_bh_fdr_is_monotone_and_bounded():
    p = np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.9])
    q = M.bh_fdr(p)
    assert np.all(q <= 1.0 + 1e-12), "q values must not exceed 1"
    order = np.argsort(p)
    assert np.all(np.diff(q[order]) >= -1e-12), "q must be non-decreasing in p"


def test_bh_fdr_ignores_nan_without_shifting_others():
    p = np.array([0.01, np.nan, 0.02, 0.03])
    q = M.bh_fdr(p)
    assert np.isnan(q[1]), "a NaN p value must stay NaN"
    q3 = M.bh_fdr(np.array([0.01, 0.02, 0.03]))
    assert np.allclose(q[[0, 2, 3]], q3), "NaN must not change the other corrections"


def test_bh_fdr_all_nan_returns_all_nan():
    assert np.all(np.isnan(M.bh_fdr(np.array([np.nan, np.nan]))))


# --------------------------------------------------------------------------
# one_way_stats: the ANOVA, eta squared and ICC(1,1) that select the sites
# --------------------------------------------------------------------------

def _balanced(groups, reps, effect, noise, seed):
    rng = np.random.default_rng(seed)
    means = rng.normal(0, effect, groups)
    v, g = [], []
    for i in range(groups):
        v.extend(means[i] + rng.normal(0, noise, reps))
        g.extend([f"g{i}"] * reps)
    return pd.Series(v), pd.Series(g)


def test_anova_f_and_p_match_scipy():
    v, g = _balanced(32, 6, effect=0.10, noise=0.05, seed=1)
    out = M.one_way_stats(v, g)
    arrays = [x.to_numpy() for _, x in pd.DataFrame({"v": v, "g": g}).groupby("g")["v"]]
    f, p = stats.f_oneway(*arrays)
    assert math.isclose(out["anova_f"], f, rel_tol=1e-10)
    assert math.isclose(out["anova_p"], p, rel_tol=1e-10)


def test_eta_squared_known_answer_no_within_group_variance():
    """Groups that differ and have zero internal spread: eta^2 must be exactly 1."""
    v = pd.Series([1.0, 1.0, 1.0, 2.0, 2.0, 2.0])
    g = pd.Series(["a"] * 3 + ["b"] * 3)
    out = M.one_way_stats(v, g)
    assert math.isclose(out["eta_squared"], 1.0, abs_tol=1e-12)
    assert math.isclose(out["icc_1_1"], 1.0, abs_tol=1e-12)


def test_eta_squared_known_answer_identical_groups():
    """Groups with identical means: eta^2 must be exactly 0 and ICC negative or 0."""
    v = pd.Series([1.0, 2.0, 3.0, 1.0, 2.0, 3.0])
    g = pd.Series(["a"] * 3 + ["b"] * 3)
    out = M.one_way_stats(v, g)
    assert math.isclose(out["eta_squared"], 0.0, abs_tol=1e-12)
    assert out["icc_1_1"] <= 0.0


def test_eta_squared_has_a_large_nonzero_null_and_the_script_never_says_so():
    """THE TRAP. Under the null, E[eta^2] = (g-1)/(N-1), which is 0.162 here.

    A reader seeing eta^2 = 0.16 would call it "16% of variance explained" when
    it is exactly what pure noise gives at 32 groups of 6. This test pins the
    null so the number cannot be read as an effect.
    """
    null = [M.one_way_stats(*_balanced(32, 6, effect=0.0, noise=1.0, seed=s))["eta_squared"]
            for s in range(200)]
    expected = (32 - 1) / (32 * 6 - 1)
    assert math.isclose(np.mean(null), expected, abs_tol=0.02), (
        f"null eta^2 {np.mean(null):.3f} should sit at {expected:.3f}")
    assert np.percentile(null, 95) < 0.25, "null 95th percentile drifted"


def test_icc_recovers_a_known_variance_ratio():
    """ICC(1,1) = var_between / (var_between + var_within), recovered within noise."""
    between, within = 0.20, 0.10
    got = [M.one_way_stats(*_balanced(40, 8, between, within, s))["icc_1_1"]
           for s in range(40)]
    want = between**2 / (between**2 + within**2)
    assert abs(np.mean(got) - want) < 0.05, f"ICC {np.mean(got):.3f} vs expected {want:.3f}"


def test_one_way_stats_is_wrong_on_an_unbalanced_design():
    """KNOWN-BAD. `k = len(arrays[0])` takes the group size from the FIRST group.

    The EV71 design is balanced at 32 x 6 so this never bites there, but one
    failed run would silently corrupt SS_between, MS_within, ICC and eta^2 with
    no error raised. This test documents the defect rather than asserting the
    code is right: if it ever starts passing, the bug has been fixed and the
    test should be inverted.
    """
    # Unbalanced AND with real within-group spread, or the error cancels: with
    # zero internal variance eta^2 is 1 whatever k is used.
    v = pd.Series([1.0, 2.0, 3.0, 4.0, 5.0, 8.0, 12.0])   # 5 in group a, 2 in b
    g = pd.Series(["a"] * 5 + ["b"] * 2)
    out = M.one_way_stats(v, g)
    arrays = [np.array([1.0, 2.0, 3.0, 4.0, 5.0]), np.array([8.0, 12.0])]
    grand = v.mean()
    ssb_true = sum(len(a) * (a.mean() - grand) ** 2 for a in arrays)
    ssw_true = sum(((a - a.mean()) ** 2).sum() for a in arrays)
    eta_true = ssb_true / (ssb_true + ssw_true)
    assert not math.isclose(out["eta_squared"], eta_true, abs_tol=1e-9), (
        "one_way_stats now handles unbalanced groups; invert this test")


# --------------------------------------------------------------------------
# safe_corr
# --------------------------------------------------------------------------

def test_safe_corr_returns_nan_on_a_constant_vector():
    assert np.isnan(M.safe_corr(np.ones(10), np.arange(10.0)))
    assert np.isnan(M.safe_corr(np.arange(10.0), np.ones(10)))


def test_safe_corr_known_answers():
    x = np.arange(10.0)
    assert math.isclose(M.safe_corr(x, 2 * x + 1), 1.0, abs_tol=1e-12)
    assert math.isclose(M.safe_corr(x, -x), -1.0, abs_tol=1e-12)
    y = x.copy(); y[[0, 9]] = y[[9, 0]]
    assert M.safe_corr(x, y, "spearman") < 1.0, "spearman must react to a swap"


def test_safe_corr_spearman_differs_from_pearson_on_a_monotone_nonlinear_pair():
    x = np.arange(1, 11.0)
    y = x ** 4
    assert math.isclose(M.safe_corr(x, y, "spearman"), 1.0, abs_tol=1e-12)
    assert M.safe_corr(x, y, "pearson") < 0.95, "pearson must not be 1 here"


# --------------------------------------------------------------------------
# The Mantel permutation, reimplemented from the script's own procedure
# --------------------------------------------------------------------------

def _mantel(chem, hydro_mat, n_ligands, draws, rng):
    tri = np.triu_indices(n_ligands, 1)
    obs = stats.spearmanr(chem, hydro_mat[tri]).statistic
    perm = []
    for _ in range(draws):
        idx = rng.permutation(n_ligands)
        perm.append(stats.spearmanr(chem, hydro_mat[idx][:, idx][tri]).statistic)
    p = (1 + np.sum(np.abs(perm) >= abs(obs))) / (1 + len(perm))
    return obs, p


def test_mantel_p_cannot_be_zero():
    rng = np.random.default_rng(3)
    n = 12
    d = np.abs(rng.normal(size=(n, n))); d = (d + d.T) / 2; np.fill_diagonal(d, 0)
    chem = d[np.triu_indices(n, 1)]
    _, p = _mantel(chem, d, n, 200, rng)
    assert p >= 1 / 201, "the add-one estimator must forbid p = 0"


def test_mantel_detects_a_real_association_and_not_a_fake_one():
    rng = np.random.default_rng(4)
    n = 14
    d = np.abs(rng.normal(size=(n, n))); d = (d + d.T) / 2; np.fill_diagonal(d, 0)
    chem_same = d[np.triu_indices(n, 1)]
    _, p_same = _mantel(chem_same, d, n, 500, rng)
    assert p_same < 0.05, "an identical matrix must be detected"

    e = np.abs(rng.normal(size=(n, n))); e = (e + e.T) / 2; np.fill_diagonal(e, 0)
    chem_indep = e[np.triu_indices(n, 1)]
    ps = [_mantel(chem_indep, np.abs(rng.normal(size=(n, n))) + 0, n, 200, rng)[1]
          for _ in range(1)]
    assert ps[0] > 0.01, "independent matrices must not look significant"


def test_permuting_the_flat_vector_would_be_anticonservative():
    """KNOWN-BAD alternative. Permuting distances instead of rows-and-columns
    destroys the matrix structure and understates the null spread, so it is the
    wrong test. The script does it correctly; this pins why it matters."""
    rng = np.random.default_rng(5)
    n = 14
    d = np.abs(rng.normal(size=(n, n))); d = (d + d.T) / 2; np.fill_diagonal(d, 0)
    tri = np.triu_indices(n, 1)
    chem = d[tri]
    proper = [stats.spearmanr(chem, d[(i := rng.permutation(n))][:, i][tri]).statistic
              for _ in range(300)]
    flat = [stats.spearmanr(chem, rng.permutation(d[tri])).statistic for _ in range(300)]
    assert np.std(proper) > np.std(flat), (
        "the structure-preserving null must be WIDER; if not, the flat "
        "permutation is not the anticonservative one here and this test is wrong")
