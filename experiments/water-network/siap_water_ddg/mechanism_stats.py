"""The estimators the mechanism analysis uses, in one place so tests can bind them.

Every function here is exercised by `tests/test_mechanism.py` with a two-sided
fixture: one input whose right answer is known and one whose wrong answer would
be produced by the defect the function is written to avoid. The analysis rule
takes that test report as an input, so no number reaches `data/` unless the
fixtures passed.

Nothing here reads a file or knows what a structure is.
"""
from __future__ import annotations

import math
import random

SEED = 20260910
N_BOOT = 2000

#: The eight conditions, and what each holds fixed. `A` is the first
#: preparation route and `B` the second; `_full` is that route's own selection
#: and `_iso` the intersection matched heavy atom for heavy atom.
CONDITIONS = (
    "A_full|wA_full",     # 1, reproduces route A's published number
    "B_full|wB_full",     # 2, reproduces route B's
    "A_full|wA_iso",      # 3, route A pocket, intersection waters
    "B_full|wB_iso",      # 4, route B pocket, intersection waters
    "A_iso|wA_iso",       # 5, everything matched, route A geometry
    "B_iso|wB_iso",       # 6, everything matched, route B geometry
    "A_iso|wA_iso_hB",    # 7, as 5 but with route B's invented water hydrogens
    "B_iso|wB_iso_hA",    # 8, as 6 but with route A's
)


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    sxx = sum((a - mx) ** 2 for a in xs)
    syy = sum((b - my) ** 2 for b in ys)
    if sxx <= 0 or syy <= 0:
        return None                       # a constant column has no correlation
    return sxy / math.sqrt(sxx * syy)


def rank(vs):
    """Average ranks, so a tie is a tie rather than an arbitrary order.

    Scoring a tie as a wrong answer is one of the four defects that reached a
    committed result on 2026-08-22, so it is a fixture here.
    """
    order = sorted(range(len(vs)), key=lambda i: vs[i])
    out = [0.0] * len(vs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and vs[order[j + 1]] == vs[order[i]]:
            j += 1
        r = (i + j) / 2 + 1
        for k in range(i, j + 1):
            out[order[k]] = r
        i = j + 1
    return out


def spearman(xs, ys):
    return pearson(rank(list(xs)), rank(list(ys)))


def r_squared(xs, ys):
    """Coefficient of determination of the ordinary least-squares fit y ~ x."""
    r = pearson(list(xs), list(ys))
    return None if r is None else r * r


def bootstrap_ci(xs, ys, clusters, estimate=spearman, level=0.95, n_boot=N_BOOT):
    """Percentile interval, resampling CLUSTERS rather than rows.

    Returns `(lo, hi, n_units)`. Resampling rows when the rows come in clusters
    is the defect that makes an interval look narrow because it counted 28 rows
    where there are 7 independent structures, so the unit is required, never
    inferred.
    """
    by: dict[str, list[tuple[float, float]]] = {}
    for x, y, c in zip(xs, ys, clusters, strict=True):
        by.setdefault(str(c), []).append((x, y))
    groups = list(by.values())
    if len(groups) < 3:
        return None
    rng = random.Random(SEED)
    stats = []
    for _ in range(n_boot):
        drawn: list[tuple[float, float]] = []
        for _ in range(len(groups)):
            drawn.extend(rng.choice(groups))
        v = estimate([p[0] for p in drawn], [p[1] for p in drawn])
        if v is not None:
            stats.append(v)
    if len(stats) < n_boot // 2:
        return None
    stats.sort()
    a = (1 - level) / 2
    return (stats[int(a * len(stats))],
            stats[min(int((1 - a) * len(stats)), len(stats) - 1)],
            len(groups))


def sign_test(successes: int, n: int) -> float:
    """Exact two-sided binomial p against a fair coin.

    At seven structures a bootstrap resolves nothing and a sign test still does,
    which is why it is computed and reported beside every interval here rather
    than instead of one.
    """
    if n == 0:
        return 1.0
    k = min(successes, n - successes)
    tail = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, 2 * tail)


def decompose(e: dict[str, float]) -> dict[str, float]:
    """Split the route-to-route swing into set membership and geometry.

    `e` maps condition name to E_WL in kcal/mol. The split is exact by
    construction, so `residual` must be zero to floating point and a nonzero one
    means the conditions were mislabelled rather than that the physics is odd.

        swing_total = (2) - (1)
                    = [(3)-(1)] + [(2)-(4)] + [(5)-(3)] + [(4)-(6)] + [(6)-(5)]
                       waters A    waters B    pocket A    pocket B    geometry
    """
    missing = [c for c in CONDITIONS if c not in e]
    if missing:
        raise KeyError(f"missing conditions: {missing}")
    c1, c2, c3, c4, c5, c6, c7, c8 = (e[c] for c in CONDITIONS)
    set_waters_a, set_waters_b = c3 - c1, c2 - c4
    set_pocket_a, set_pocket_b = c5 - c3, c4 - c6
    swing_set = set_waters_a + set_waters_b + set_pocket_a + set_pocket_b
    swing_geo = c6 - c5
    return {
        "e_wl_route_a": c1, "e_wl_route_b": c2,
        "e_wl_iso_a": c5, "e_wl_iso_b": c6,
        "swing_total": c2 - c1,
        "swing_set": swing_set,
        "swing_geometry": swing_geo,
        "set_waters_a": set_waters_a, "set_waters_b": set_waters_b,
        "set_pocket_a": set_pocket_a, "set_pocket_b": set_pocket_b,
        # the two orders of the same two-factor swap. Their difference is the
        # interaction between the water hydrogens and the pocket, and it is the
        # internal consistency check on the whole decomposition.
        "geo_waterH": c7 - c5, "geo_pocket": c6 - c7,
        "geo_waterH_alt": c6 - c8, "geo_pocket_alt": c8 - c5,
        "geo_interaction": (c7 - c5) - (c6 - c8),
        "residual": (c2 - c1) - (swing_set + swing_geo),
    }


def envelope(observed: float, draws: list[float]) -> dict:
    """Where an observed value sits in a random control's own distribution.

    `inside` is False only when the observed value is outside the full range of
    the draws, so a degenerate control, every draw identical, cannot report an
    observation equal to it as an outlier.
    """
    if not draws:
        return {"n_draws": 0, "lo": None, "hi": None, "inside": None,
                "n_below": 0, "p_two_sided": None}
    lo, hi = min(draws), max(draws)
    n_below = sum(1 for d in draws if d < observed)
    n_extreme = sum(1 for d in draws if abs(d - _mean(draws)) >= abs(observed - _mean(draws)))
    return {"n_draws": len(draws), "lo": lo, "hi": hi,
            "inside": lo <= observed <= hi, "n_below": n_below,
            "p_two_sided": (n_extreme + 1) / (len(draws) + 1)}


def _mean(vs):
    return sum(vs) / len(vs)
