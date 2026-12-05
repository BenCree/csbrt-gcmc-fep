#!/usr/bin/env python
"""The estimators, kept apart from the rule that calls them so they can be tested.

Every function here is pure: arrays in, numbers out, no file reading and no
plotting. `test_gcmc_docking_waters.py` gives each one a case whose answer is
known before it runs, in both directions, and the analysis rule takes that test
report as an input so a failing test removes the analysis output.

THE UNIT OF ANALYSIS IS THE LIGAND. Cells sharing a ligand are not independent:
the same molecule is docked into eleven receptors and its conformational
awkwardness travels with it. Section 66 resampled ligands for exactly this
reason and this file does the same. A bootstrap over cells would give an
interval about a third too narrow.
"""

from __future__ import annotations

import numpy as np

#: A top-1 pose this close to the crystal ligand counts as recovered. The
#: threshold job 66901 and job 67952 both used, so the arms are comparable.
HIT_A = 2.0


def success(rmsd: np.ndarray, threshold: float = HIT_A) -> np.ndarray:
    """1 where the top-1 pose is within `threshold`, 0 where it is not.

    A missing RMSD is neither: it propagates as NaN so a failed docking cannot
    silently become a failure to dock well.
    """
    r = np.asarray(rmsd, dtype=float)
    out = np.where(r < threshold, 1.0, 0.0)
    return np.where(np.isnan(r), np.nan, out)


def paired_rate_difference(succ_a, succ_b, ligands, n_boot: int = 10000,
                           seed: int = 20260910):
    """Difference in top-1 success rate, arm A minus arm B, resampling LIGANDS.

    Both arms are scored on the same cells, so the difference is paired
    cell by cell; the bootstrap then resamples ligands with replacement and
    recomputes the rate over every cell belonging to a drawn ligand. Cells whose
    RMSD is missing in either arm are dropped from BOTH, so the two rates are
    always over the same rows.

    Returns a dict carrying the difference in percentage points, its 95%
    interval, a two-sided sign-test p value over ligands, the R squared between
    the two arms' per-ligand rates, and the counts a reader needs to size it.
    """
    a = np.asarray(succ_a, dtype=float)
    b = np.asarray(succ_b, dtype=float)
    lig = np.asarray(ligands)
    ok = ~(np.isnan(a) | np.isnan(b))
    a, b, lig = a[ok], b[ok], lig[ok]
    if len(a) == 0:
        return dict(delta_pp=np.nan, ci_lo=np.nan, ci_hi=np.nan, p_sign=np.nan,
                    r2=np.nan, n_cells=0, n_ligands=0, n_discordant=0,
                    rate_a=np.nan, rate_b=np.nan, n_ligand_wins=0,
                    n_ligand_losses=0)

    uniq, inv = np.unique(lig, return_inverse=True)
    groups = [np.flatnonzero(inv == i) for i in range(len(uniq))]

    delta = 100.0 * (a.mean() - b.mean())
    rng = np.random.default_rng(seed)
    boot = np.empty(n_boot)
    n_g = len(groups)
    for i in range(n_boot):
        pick = rng.integers(0, n_g, n_g)
        idx = np.concatenate([groups[j] for j in pick])
        boot[i] = 100.0 * (a[idx].mean() - b[idx].mean())
    lo, hi = np.percentile(boot, [2.5, 97.5])

    # Per-ligand rates, which are what the sign test and R squared use.
    ra = np.array([a[g].mean() for g in groups])
    rb = np.array([b[g].mean() for g in groups])
    d = ra - rb
    wins, losses = int((d > 0).sum()), int((d < 0).sum())
    p = _sign_test(wins, losses)
    r2 = float(np.corrcoef(ra, rb)[0, 1] ** 2) if len(ra) > 1 and ra.std() > 0 \
        and rb.std() > 0 else np.nan
    return dict(delta_pp=float(delta), ci_lo=float(lo), ci_hi=float(hi),
                p_sign=float(p), r2=r2, n_cells=int(len(a)),
                n_ligands=int(n_g), n_discordant=int((a != b).sum()),
                rate_a=float(100 * a.mean()), rate_b=float(100 * b.mean()),
                n_ligand_wins=wins, n_ligand_losses=losses)


def _sign_test(wins: int, losses: int) -> float:
    """Exact two-sided binomial sign test on ligands that moved.

    Ligands whose two arms tie carry no information about direction and are
    excluded, which is the standard treatment and is stated because excluding
    them silently would inflate the apparent sample.
    """
    from math import comb
    n = wins + losses
    if n == 0:
        return 1.0
    k = min(wins, losses)
    tail = sum(comb(n, i) for i in range(0, k + 1)) / 2 ** n
    return min(1.0, 2 * tail)


def cluster_bootstrap_spearman(x, y, groups, n_boot: int = 10000,
                               seed: int = 20260910):
    """Spearman correlation with an interval resampling GROUPS, not rows.

    Used for the mechanism relationship, where one row is a (cell, arm) and the
    group is the ligand.
    """
    from scipy.stats import spearmanr
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    g = np.asarray(groups)
    ok = ~(np.isnan(x) | np.isnan(y))
    x, y, g = x[ok], y[ok], g[ok]
    if len(x) < 3:
        return dict(rho=np.nan, ci_lo=np.nan, ci_hi=np.nan, p=np.nan, n=len(x))
    rho, p = spearmanr(x, y)
    uniq, inv = np.unique(g, return_inverse=True)
    idxs = [np.flatnonzero(inv == i) for i in range(len(uniq))]
    rng = np.random.default_rng(seed)
    boot = np.empty(n_boot)
    for i in range(n_boot):
        pick = rng.integers(0, len(idxs), len(idxs))
        sel = np.concatenate([idxs[j] for j in pick])
        if np.std(x[sel]) == 0 or np.std(y[sel]) == 0:
            boot[i] = np.nan
        else:
            boot[i] = spearmanr(x[sel], y[sel]).statistic
    lo, hi = np.nanpercentile(boot, [2.5, 97.5])
    return dict(rho=float(rho), ci_lo=float(lo), ci_hi=float(hi),
                p=float(p), n=int(len(x)))


def verdict(ci_lo: float, ci_hi: float) -> str:
    """Three outcomes, never two. An interval containing zero is UNRESOLVED."""
    if np.isnan(ci_lo) or np.isnan(ci_hi):
        return "UNRESOLVED"
    if ci_lo > 0:
        return "HELPS"
    if ci_hi < 0:
        return "HARMS"
    return "UNRESOLVED"
