"""The estimators for the held-out EV71 test, in one place so the tests can reach them.

Every number in this experiment is a rank correlation over rows that are NOT
independent: a ligand contributes about 28 sites, and those 28 share a pocket, a
topology and a trajectory. So nothing here resamples rows. `cluster_bootstrap_ci`
resamples LIGANDS, `permutation_p` permutes WITHIN ligand, and
`within_group_rank_residual` centres within ligand as a side effect of removing
the covariate. The resampling unit is an argument in each case, never a default.

WHY THE BOOTSTRAP IS BYTE-COMPATIBLE WITH CLAIMCHECK. `cluster_bootstrap_ci`
reproduces `claimcheck.relate.bootstrap_ci` exactly: the same seed 20260815, the
same 2000 draws, the same first-appearance ordering of groups, the same
percentile indices. That is deliberate and it is a check that can fail. The
analysis rule computes every interval here and `check_claims` computes it again
from the published CSV; if the two disagree, the table and the verdict are not
describing the same data, and the disagreement shows up as a number rather than
as nothing.

WHAT A PARTIAL CORRELATION IS HERE. `relate` correlates two columns of one file
and nothing else, so a partial has to be MADE into columns rather than computed
in the head of whoever reads the table. Within each ligand the predictor and the
response are ranked, each is regressed on the ranked covariate by least squares,
and the residuals are what get written. Their correlation is the partial at fixed
covariate, and because ranks are centred within ligand it is also free of any
per-ligand offset.

THREE OUTCOMES, NEVER TWO. Every estimator returns None where the quantity is
undefined rather than 0.0. A constant column has no correlation on it, and
returning zero would be a conclusion that has not been earned.
"""
from __future__ import annotations

import math
import random
from collections import OrderedDict

# The same constants claimcheck.relate uses, so an interval computed here and an
# interval computed there are the same interval rather than two opinions.
N_BOOT, BOOT_SEED = 2000, 20260815

#: The permutation control's seed. Fixed in context.toml before the data existed.
PERM_SEED = 20260910


def ranks(v):
    """Average ranks, 1-based, ties averaged.

    Ties take the average rank because assigning them arbitrary distinct ranks
    invents an ordering the data does not have. That matters more here than
    usual: 26 of the 33 sites sit at a median residence of 1 to 5 frames, so most
    of this column IS ties, and breaking them arbitrarily would be most of the
    correlation.
    """
    order = sorted(range(len(v)), key=lambda i: v[i])
    out = [0.0] * len(v)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            out[order[k]] = avg
        i = j + 1
    return out


def pearson(xs, ys):
    """r, or None where it is undefined rather than zero."""
    n = len(xs)
    if n < 3:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    if sxx == 0 or syy == 0:
        return None
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return sxy / math.sqrt(sxx * syy)


def spearman(xs, ys):
    """Pearson on average ranks. None where undefined."""
    if len(xs) < 3:
        return None
    return pearson(ranks(list(xs)), ranks(list(ys)))


def _groups(pairs, clusters):
    """Group pairs by cluster, in first-appearance order.

    First-appearance order rather than sorted order because that is what
    claimcheck.relate does, and the bootstrap draws depend on it. Two orderings
    give two different intervals from the same data, and only one of them is
    the one the published verdict used.
    """
    by = OrderedDict()
    for p, c in zip(pairs, clusters):
        by.setdefault(c, []).append(p)
    return list(by.values())


def cluster_bootstrap_ci(xs, ys, clusters, level=0.95, estimate=spearman,
                         n_boot=N_BOOT, seed=BOOT_SEED):
    """Percentile CI resampling CLUSTERS, or None with too few of them.

    Returns (lo, hi, n_units). `n_units` is the number of independent units
    actually resampled, which is the number a reader needs to judge the width and
    which differs from the row count by about thirty times here.
    """
    pairs = list(zip(xs, ys))
    groups = _groups(pairs, clusters)
    if len(groups) < 3:
        return None
    rng = random.Random(seed)
    stats = []
    for _ in range(n_boot):
        drawn = []
        for _ in range(len(groups)):
            drawn.extend(rng.choice(groups))
        r = estimate([p[0] for p in drawn], [p[1] for p in drawn])
        if r is not None:
            stats.append(r)
    if len(stats) < n_boot // 2:
        return None
    stats.sort()
    a = (1 - level) / 2
    return (stats[int(a * len(stats))],
            stats[min(int((1 - a) * len(stats)), len(stats) - 1)],
            len(groups))


def permute_within_group(values, clusters, seed=PERM_SEED):
    """Shuffle `values` among the rows sharing a cluster, preserving the multiset.

    The per-ligand distribution and its tie structure survive exactly; only the
    pairing between a value and a site is destroyed. Shuffling the whole column
    instead would also destroy the between-ligand differences in energy scale,
    which is a second change and would make the control test two things at once.
    """
    rng = random.Random(seed)
    idx = OrderedDict()
    for i, c in enumerate(clusters):
        idx.setdefault(c, []).append(i)
    out = [None] * len(values)
    for c, rows in idx.items():
        vals = [values[i] for i in rows]
        rng.shuffle(vals)
        for i, v in zip(rows, vals):
            out[i] = v
    return out


def within_group_rank_residual(values, covariate, clusters):
    """Within-cluster rank of `values`, less its least-squares fit on rank(covariate).

    Returns a list the same length as `values`. Where a cluster's covariate is
    constant no fit exists, and the residual is then the centred rank: the
    covariate could not have explained anything, so removing nothing is the
    correct answer rather than an error.
    """
    idx = OrderedDict()
    for i, c in enumerate(clusters):
        idx.setdefault(c, []).append(i)
    out = [0.0] * len(values)
    for c, rows in idx.items():
        rv = ranks([values[i] for i in rows])
        rc = ranks([covariate[i] for i in rows])
        n = len(rows)
        mv, mc = sum(rv) / n, sum(rc) / n
        scc = sum((x - mc) ** 2 for x in rc)
        if scc == 0:
            for i, v in zip(rows, rv):
                out[i] = v - mv
            continue
        svc = sum((v - mv) * (x - mc) for v, x in zip(rv, rc))
        b = svc / scc
        for i, v, x in zip(rows, rv, rc):
            out[i] = v - (mv + b * (x - mc))
    return out


def permutation_p(xs, ys, clusters, observed=None, n_perm=10000, seed=BOOT_SEED,
                  estimate=spearman):
    """Two-sided p from permuting x WITHIN cluster, which is the design's own null.

    The null being tested is the one the random control embodies: the sites of a
    ligand carry these energies in some order, and the question is whether the
    observed order is special. Permuting the whole column would additionally
    break the between-ligand scale and would test a null nobody claimed.

    Reported as (n_at_least_as_extreme + 1) / (n_perm + 1), which cannot return
    zero. A p of 0 from a finite permutation set is a statement the data cannot
    support.
    """
    xs, ys, clusters = list(xs), list(ys), list(clusters)
    if observed is None:
        observed = estimate(xs, ys)
    if observed is None:
        return None
    rng = random.Random(seed)
    idx = OrderedDict()
    for i, c in enumerate(clusters):
        idx.setdefault(c, []).append(i)
    hits = 0
    scratch = list(xs)
    for _ in range(n_perm):
        for c, rows in idx.items():
            vals = [xs[i] for i in rows]
            rng.shuffle(vals)
            for i, v in zip(rows, vals):
                scratch[i] = v
        r = estimate(scratch, ys)
        if r is not None and abs(r) >= abs(observed) - 1e-12:
            hits += 1
    return (hits + 1) / (n_perm + 1)


def per_group_rho(xs, ys, clusters, min_n=8, estimate=spearman):
    """rho within each cluster, or None where the cluster is too small to carry one.

    `min_n` is a declared refusal, not a filter applied to the result. A cluster
    below it returns None, which travels to the report as `unverifiable`; folding
    it in as a zero would count "could not tell" as "no effect", and folding it
    out silently would let the threshold be chosen after seeing which side of it
    each ligand fell.
    """
    idx = OrderedDict()
    for i, c in enumerate(clusters):
        idx.setdefault(c, []).append(i)
    out = OrderedDict()
    for c, rows in idx.items():
        if len(rows) < min_n:
            out[c] = (None, len(rows))
            continue
        out[c] = (estimate([xs[i] for i in rows], [ys[i] for i in rows]), len(rows))
    return out


def sign_test(values):
    """(n_negative, n_usable, two-sided exact binomial p at 0.5).

    Zeros and Nones are not votes and are excluded from n_usable, with the count
    returned so the exclusion is visible rather than silent.
    """
    usable = [v for v in values if v is not None and v == v and v != 0.0]
    n = len(usable)
    neg = sum(1 for v in usable if v < 0)
    if n == 0:
        return neg, n, None
    # Exact two-sided binomial at p = 0.5: symmetric, so double the smaller tail
    # and cap at 1. Written out rather than imported so the tests can check it
    # against a hand-computed value without pulling in scipy.
    k = min(neg, n - neg)
    tail = sum(math.comb(n, i) for i in range(0, k + 1)) / (2.0 ** n)
    return neg, n, min(1.0, 2.0 * tail)


def r_squared(rho):
    """The squared rank correlation, or None.

    Named for what it is. This is rho squared, the fraction of variance in the
    RANKS accounted for, not the R squared of a straight line through the raw
    kcal/mol and frames, and the two are different numbers on data this skewed.
    """
    return None if rho is None else rho * rho
