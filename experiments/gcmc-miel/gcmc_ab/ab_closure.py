"""Cycle closure with GCMC on and off, on one shared cycle basis, in triplicate.

## The question, and why closure rather than correlation with experiment

Does running Loch's GCMCSampler inside every bound-leg lambda window change the
computed free energy across a whole FEP network, and does it make the network
more internally consistent?

Closure is the estimator here and correlation with experiment is not, for two
reasons that are both measured rather than argued. Closure needs no experimental
label, so it cannot be confounded by the quality of the reference data: around
any closed loop of edges the free energies must sum to zero because the sum is a
difference of state functions, and any departure is error the calculation cannot
blame on an assay. And three replicates of ONE protocol on this very network
span Spearman -0.061 to +0.696 against experiment, so at this sample size a
correlation with experiment cannot separate a method effect from a seed effect.

## One basis, computed once, so the comparison is paired

`paros_rowanfep/cycles.py` computes a cycle basis per arm from that arm's own
rows. That is right for publishing one arm and wrong for comparing two: if the
two arms' edge sets differ at all the bases differ, and cycle 7 of one arm is
then not cycle 7 of the other. So the basis here is computed ONCE, on the edge
set common to every arm-replicate, and every arm is scored on those same cycles.
Cycle index means the same loop in all six arm-replicates, which is what makes a
per-cycle paired difference a paired difference.

`cycle_basis` itself is IMPORTED from `paros_rowanfep/cycles.py` and the network
solve from `paros_rowanfep/network.py`. Neither is reimplemented: a second
implementation would give a closure that differs from the published standard's
for a reason nobody could attribute to the graph rather than to the code.

## Chi-squared is taken from the fit, not from the basis

Summing `residual^2 / expected^2` over basis cycles counts the same edge error
several times, because basis cycles share edges. The chi-squared reported here
is the weighted network fit's, `sum((DDG - (G_b - G_a)) / sigma)^2` at
`dof = m - (n - 1)`, whose degrees of freedom ARE the dimension of the cycle
space. A reduced chi-squared of 100 says the stated edge error bars are ten
times too small.

## Four controls, because a closure number has no scale on its own

1. THE FREE LEG. Neither arm runs GCMC in the free leg, so the free leg's
   on-minus-off difference is seed noise by construction, on the same edges,
   the same cycles and the same estimator. It bounds what a bound-leg difference
   has to exceed to mean anything, and it is an empirical null rather than an
   assumed one.
2. THE WITHIN-ARM REPLICATE SPREAD. The same protocol rerun differs from itself.
   A between-arm change no larger than that is the seed reappearing under
   another name.
3. A WITHIN-REPLICATE PERMUTATION of the edge free energies across the fixed
   topology, which preserves the marginal distribution of edge magnitudes and
   destroys thermodynamic consistency. Its residuals are what a cycle closes to
   when nothing holds it together, and they are the scale the real residuals are
   read against.
4. A SEEDED UNIFORM DRAW per cycle, the registered random control, which also
   displays how wide an interval this many cycles buys.

## What one row means

`ab_cycles.csv`: one independent cycle in one arm-replicate. `closure_kcal_mol`
is the signed sum of the directed free energies around that loop, traversed
a to b as measured and b to a with the sign flipped, and it must be zero.
`ab_cycle_pairs.csv`: one cycle, with the two arms beside each other, averaged
over the replicates that cycle has in both arms; `improvement` is
`|closure_off| - |closure_on|`, so POSITIVE MEANS GCMC CLOSES BETTER.
Intervals resample CYCLES, never rows, because three replicates of one cycle are
not three independent observations of it.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, "/home/ben/code/al_mace/paros_rowanfep")
from cycles import cycle_basis          # noqa: E402
from network import solve               # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from analyse_gcmc_ab import read_run    # noqa: E402

ARMS = ("gcmc_off", "gcmc_on")


# --------------------------------------------------------------------------
# estimators
# --------------------------------------------------------------------------

def sign_test(diffs):
    """Two-sided exact binomial on the signs, exact zeros discarded."""
    d = [x for x in diffs if x != 0]
    n = len(d)
    if n == 0:
        return 0, 0, 1.0
    k = sum(1 for x in d if x > 0)
    tail = lambda m: sum(math.comb(n, i) for i in range(m + 1)) / 2 ** n
    return k, n, min(1.0, 2 * tail(min(k, n - k)))


def boot_median(vals, seed=0, n=10000):
    """Percentile interval for the median, resampling the values given.

    The caller passes ONE value per independent unit. Passing one per row would
    treat three replicates of a cycle as three cycles and report an interval
    about 1.7 times too narrow.
    """
    v = [x for x in vals if x is not None]
    if len(v) < 3:
        return None
    rng = np.random.default_rng(seed)
    a = np.asarray(v, float)
    stats = np.median(rng.choice(a, size=(n, len(a)), replace=True), axis=1)
    return float(np.percentile(stats, 2.5)), float(np.percentile(stats, 97.5))


def r_squared(xs, ys):
    """Square of the Pearson correlation, or None where it is undefined."""
    n = len(xs)
    if n < 3:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    if sxx == 0 or syy == 0:
        return None
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return (sxy / math.sqrt(sxx * syy)) ** 2


def closures(basis, pairs, values):
    """Signed sums for a whole basis, with the edge directions taken from
    `pairs` rather than from a module-level global."""
    out = []
    for loop in basis:
        total, ok = 0.0, True
        for e, frm, to in loop:
            v = values[e]
            if v is None:
                ok = False
                break
            a, b = pairs[e]
            total += v if (frm, to) == (a, b) else -v
        out.append(total if ok else None)
    return out


def expected_closures(basis, uncs):
    """Quadrature sum of the edges' own stated uncertainties around each loop:
    the closure error MBAR expects if its error bars mean what they say."""
    out = []
    for loop in basis:
        var, ok = 0.0, True
        for e, _f, _t in loop:
            u = uncs[e]
            if u is None:
                ok = False
                break
            var += u * u
        out.append(math.sqrt(var) if ok else None)
    return out


def permutation_null(basis, pairs, values, seed, n_perm):
    """|closure| per cycle under `n_perm` within-replicate permutations.

    The edge values are dealt onto the fixed topology in a random order, which
    keeps the marginal distribution of edge magnitudes and destroys the
    thermodynamic consistency that makes a cycle close. Returns, per cycle, the
    median |closure| over the draws, and the pooled list of every draw.
    """
    rng = np.random.default_rng(seed)
    v = np.asarray([x for x in values], float)
    per_cycle = [[] for _ in basis]
    pooled = []
    for _ in range(n_perm):
        shuffled = list(rng.permutation(v))
        for ci, c in enumerate(closures(basis, pairs, shuffled)):
            if c is not None:
                per_cycle[ci].append(abs(c))
                pooled.append(abs(c))
    med = [float(np.median(x)) if x else None for x in per_cycle]
    return med, pooled


# --------------------------------------------------------------------------
# selftest
# --------------------------------------------------------------------------

def _ring(n):
    """A ring of n ligands: n edges, n nodes, exactly one independent cycle."""
    names = [f"L{i}" for i in range(n)]
    return [(names[i], names[(i + 1) % n]) for i in range(n)]


def _grid_network():
    """A network with several independent cycles and a bridge, so the fixtures
    are not all one triangle."""
    return [("a", "b"), ("b", "c"), ("c", "a"),
            ("c", "d"), ("d", "e"), ("e", "c"),
            ("a", "d"), ("e", "p")]


def selftest() -> int:
    """Two-sided on every estimator that carries a verdict here.

    A perfect network recovers exactly zero closure. A permuted one recovers the
    random scale. Two identical arms tie, and the tie is reported as a tie rather
    than as a win for whichever was listed first.
    """
    ok = True

    def fail(msg):
        nonlocal ok
        print(f"    FAIL: {msg}")
        ok = False

    pairs = _grid_network()
    basis = cycle_basis(pairs)
    print(f"  fixture network: {len({n for p in pairs for n in p})} nodes, "
          f"{len(pairs)} edges, {len(basis)} independent cycles (want 3)")
    if len(basis) != 3:
        fail("the fixture's cycle rank is not E - V + C")

    # 1. PERFECT. Edges generated from true per-ligand free energies close exactly.
    truth = {"a": 0.0, "b": 1.3, "c": -0.7, "d": 2.2, "e": 0.4, "p": -1.1}
    perfect = [truth[b] - truth[a] for a, b in pairs]
    cl = closures(basis, pairs, perfect)
    print(f"  perfect network      : max|closure| = {max(abs(x) for x in cl):.2e} "
          f"kcal/mol (want 0)")
    if max(abs(x) for x in cl) > 1e-9:
        fail("a thermodynamically consistent network did not close")

    # 2. RANDOM. Values with no consistency do not close, and the permutation
    #    null of a PERFECT network reaches the same scale, which is what makes
    #    it a null rather than a second measurement.
    rng = np.random.default_rng(7)
    rand = list(rng.normal(0, 1.0, len(pairs)))
    cr = [abs(x) for x in closures(basis, pairs, rand)]
    med_perm, pooled = permutation_null(basis, pairs, perfect, seed=7, n_perm=2000)
    print(f"  random values        : median|closure| = {statistics.median(cr):.3f}")
    print(f"  permuted perfect     : median|closure| = "
          f"{statistics.median(pooled):.3f} (both must be well above 0)")
    if statistics.median(cr) < 0.1 or statistics.median(pooled) < 0.1:
        fail("inconsistent free energies closed anyway; the estimator is not reading the graph")
    ratio = statistics.median(pooled) / statistics.median(cr)
    if not 0.2 < ratio < 5.0:
        fail(f"the permutation null is {ratio:.2f}x the random scale; it is not calibrated")

    # 3. TIE. Two identical arms improve by exactly nothing, and the sign test
    #    must call that 1.0 rather than scoring ties for one side.
    imp = [abs(x) - abs(y) for x, y in zip(cr, cr)]
    k, n, p = sign_test(imp)
    print(f"  identical arms       : improvement {imp}, sign test {k}/{n} p={p:.3f} (want 1.0)")
    if p < 0.999 or any(abs(x) > 1e-12 for x in imp):
        fail("two identical arms did not tie")

    # 4. A KNOWN IMPROVEMENT. One arm perfect, one arm noisy: every cycle must
    #    improve, the sign test must reach its floor, and the interval exclude 0.
    ring = _ring(12)
    rbasis = cycle_basis(ring)
    tr = {f"L{i}": float(rng.normal(0, 2)) for i in range(12)}
    good = [tr[b] - tr[a] for a, b in ring]
    many = []
    for c in range(18):                       # 18 cycles, as the real basis has
        r2 = _ring(5)
        b2 = cycle_basis(r2)
        t2 = {f"L{i}": float(rng.normal(0, 2)) for i in range(5)}
        g2 = [t2[b] - t2[a] for a, b in r2]
        bad2 = [v + float(rng.normal(0, 1.0)) for v in g2]
        cg = closures(b2, r2, g2)[0]
        cb = closures(b2, r2, bad2)[0]
        many.append(abs(cb) - abs(cg))
    k, n, p = sign_test(many)
    ci = boot_median(many, seed=1)
    print(f"  perfect vs noisy     : {k}/{n} cycles favour the perfect arm, "
          f"p={p:.2e}, CI [{ci[0]:+.3f}, {ci[1]:+.3f}] (must exclude 0)")
    if k != n or ci[0] <= 0:
        fail("a real improvement was not resolved")

    # 5. THE SIGN TEST FLOOR at the size this design has, stated so a p value at
    #    the floor is read as the design's ceiling rather than as strength.
    k, n, p = sign_test([1.0] * 18)
    print(f"  18 cycles all one way: p = {p:.3e} (the floor, 2/2^18 = {2 / 2**18:.3e})")
    if abs(p - 2 / 2 ** 18) > 1e-12:
        fail("the exact binomial floor is wrong at 18 cycles")
    k, n, p = sign_test([1, -1] * 9)
    print(f"  18 cycles split evenly: {k}/{n} p={p:.3f} (want 1.0)")
    if p < 0.999:
        fail("an even split was called significant")

    # 6. THE INTERVAL, both ways.
    lo, hi = boot_median([0.0] * 18, seed=0)
    print(f"  zero improvements    : CI [{lo:.3f}, {hi:.3f}] (must be degenerate at 0)")
    if abs(lo) > 1e-9 or abs(hi) > 1e-9:
        fail("a degenerate sample produced a non-degenerate interval")
    lo, hi = boot_median(list(rng.normal(0, 1.0, 18)), seed=0)
    print(f"  pure noise           : CI [{lo:+.3f}, {hi:+.3f}] (must contain 0)")
    if lo > 0 or hi < 0:
        fail("noise produced an interval excluding zero")

    # 7. DIRECTION. Traversing an edge backwards must flip its sign, or a cycle
    #    closes by cancellation that is not there.
    tri = [("a", "b"), ("b", "c"), ("a", "c")]
    tb = cycle_basis(tri)
    v = [1.0, 1.0, 2.0]                       # a->b + b->c - a->c = 0
    print(f"  direction handling   : closure = {closures(tb, tri, v)[0]:+.3f} (want 0)")
    if abs(closures(tb, tri, v)[0]) > 1e-12:
        fail("an edge traversed backwards did not flip sign")

    # 8. EXPECTED CLOSURE is a quadrature sum, not a sum.
    e = expected_closures(tb, [0.3, 0.4, 0.0])
    print(f"  expected closure     : {e[0]:.3f} (want 0.500, quadrature not 0.700)")
    if abs(e[0] - 0.5) > 1e-9:
        fail("the expected closure is not a quadrature sum")

    # 9. R SQUARED, both ways.
    xs = [1.0, 2, 3, 4, 5]
    print(f"  R2 of y = 2x         : {r_squared(xs, [2 * x for x in xs]):.3f} (want 1.0)")
    if abs(r_squared(xs, [2 * x for x in xs]) - 1.0) > 1e-9:
        fail("R2 of an exact line is not 1")
    if r_squared(xs, [1.0] * 5) is not None:
        fail("R2 against a constant returned a number where there is none")

    print("selftest PASS" if ok else "selftest FAIL")
    return 0 if ok else 1


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", default="data/runs")
    ap.add_argument("--manifest", default="data/manifest.tsv")
    ap.add_argument("--topology", default=None,
                    help="ab_topology.csv. Given, the report says how much of "
                         "the reachable network this basis actually covers, so "
                         "a partial campaign cannot be read as the finished one.")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--n-perm", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--cycles")
    ap.add_argument("--cycle-pairs")
    ap.add_argument("--summary")
    ap.add_argument("--quarantine")
    ap.add_argument("--report")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()

    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    man = list(csv.DictReader(open(a.manifest), delimiter="\t"))
    states = {r["edge_id"]: (r["state_a"], r["state_b"]) for r in man}
    say(f"manifest {a.manifest}: {len(states)} edges declared")

    # ---- read every run, arm VERIFIED from the run's own signature ----------
    quarantine = []
    got = {}
    for arm, rep, edge in itertools.product(ARMS, range(1, a.reps + 1), sorted(states)):
        msgs = []
        r = read_run(Path(a.runs), arm, rep, edge, msgs.append)
        if r is None:
            if msgs:
                quarantine.append({"arm": arm, "replicate": rep, "edge": edge,
                                   "reason": msgs[0].strip().split(": ", 1)[-1]})
            continue
        got[(arm, rep, edge)] = r
    for arm in ARMS:
        n = sum(1 for k in got if k[0] == arm)
        say(f"  {arm:9} {n} of {len(states) * a.reps} edge-replicates accepted")
    if quarantine:
        say(f"  {len(quarantine)} refused; see {a.quarantine}")

    # ---- the edge set common to EVERY arm-replicate -------------------------
    cells = [(arm, rep) for arm in ARMS for rep in range(1, a.reps + 1)]
    common = sorted(e for e in states
                    if all((arm, rep, e) in got for arm, rep in cells))
    say(f"  {len(common)} edges present in all {len(cells)} arm-replicates; "
        f"the cycle basis is built on those and on nothing else")
    if len(common) < 3:
        say("")
        say("too few common edges for a cycle basis; writing empty tables so the "
            "rule is complete and the campaign is not blocked")
        for path, cols in ((a.cycles, ["arm", "replicate", "cycle_index"]),
                           (a.cycle_pairs, ["cycle_index"]),
                           (a.summary, ["scope"])):
            with open(path, "w", newline="") as fh:
                csv.DictWriter(fh, fieldnames=cols).writeheader()
        _write(a.quarantine, quarantine,
               ["arm", "replicate", "edge", "reason"])
        if a.report:
            Path(a.report).write_text("\n".join(lines) + "\n")
        return 0

    pairs = [states[e] for e in common]
    basis = cycle_basis(pairs)
    nodes = {n for p in pairs for n in p}
    say(f"  {len(nodes)} ligands, {len(common)} edges, {len(basis)} independent "
        f"cycles. THE RESAMPLING UNIT FOR EVERY CLOSURE INTERVAL IS THE CYCLE, "
        f"so n = {len(basis)}.")

    # COMPLETENESS, STATED RATHER THAN INFERRED. A campaign still running gives a
    # smaller common edge set and therefore a smaller basis, and every interval
    # below is narrower or wider for that reason alone. Saying so here is what
    # stops an interim table being quoted as the finished one.
    if a.topology:
        topo = list(csv.DictReader(open(a.topology, newline="")))
        want = next((r for r in topo if r["network"] == "reachable"), None)
        plan = next((r for r in topo if r["network"] == "planned"), None)
        if want and plan:
            we, wc = int(want["n_edges"]), int(want["n_independent_cycles"])
            pe, pc = int(plan["n_edges"]), int(plan["n_independent_cycles"])
            if len(common) < we:
                say(f"  PARTIAL: the reachable network carries {we} edges and "
                    f"{wc} independent cycles, and this basis has {len(common)} "
                    f"and {len(basis)}. {we - len(common)} edges are missing from "
                    f"at least one arm-replicate, so EVERY NUMBER BELOW IS "
                    f"INTERIM and its interval is set by {len(basis)} cycles "
                    f"rather than {wc}.")
            elif len(common) == we:
                say(f"  COMPLETE: this is the whole reachable network, {we} edges "
                    f"and {wc} independent cycles, in all {len(cells)} "
                    f"arm-replicates.")
            else:
                # RECOVERED. `fep_ab_recover.sbatch` reruns the edges #307 made
                # unreachable, under a renumbered manifest, so the campaign can
                # exceed what a replay of the ORIGINAL lookup says is reachable.
                # Saying nothing here would report a 51-edge network as a
                # 48-edge one and quietly keep the old cycle count.
                say(f"  RECOVERED: this basis has {len(common)} edges and "
                    f"{len(basis)} independent cycles, MORE than the {we} and "
                    f"{wc} a replay of the original array lookup reaches. Edges "
                    f"unreachable under ERRORS #307 have been rerun, so the "
                    f"network is now {len(common)} of the {pe} planned and the "
                    f"closure design has {len(basis)} of {pc} cycles. Any number "
                    f"quoted against an 18-cycle basis is superseded.")

    # ---- closure per arm-replicate, on the SHARED basis ---------------------
    LEGS = ("ddg", "bound", "free")
    cyc_rows = []
    perm_pooled = defaultdict(list)
    chi2 = {}
    for arm, rep in cells:
        vals = {leg: [got[(arm, rep, e)][leg] for e in common] for leg in LEGS}
        uncs = [got[(arm, rep, e)]["unc"] for e in common]
        exp = expected_closures(basis, uncs)
        cl = {leg: closures(basis, pairs, vals[leg]) for leg in LEGS}
        med_perm, pooled = permutation_null(basis, pairs, vals["ddg"],
                                            seed=a.seed + 1000 * rep + len(arm),
                                            n_perm=a.n_perm)
        perm_pooled[arm] += pooled

        _, _, _, c2, _, _ = solve(
            [(states[e][0], states[e][1], got[(arm, rep, e)]["ddg"],
              got[(arm, rep, e)]["unc"]) for e in common], weighted=True)
        chi2[(arm, rep)] = c2

        for ci in range(len(basis)):
            cyc_rows.append({
                "arm": arm, "replicate": rep, "cycle_index": ci,
                "cycle_length": len(basis[ci]),
                "closure_kcal_mol": round(cl["ddg"][ci], 6),
                "abs_closure_kcal_mol": round(abs(cl["ddg"][ci]), 6),
                "bound_closure_kcal_mol": round(cl["bound"][ci], 6),
                "free_closure_kcal_mol": round(cl["free"][ci], 6),
                "abs_free_closure_kcal_mol": round(abs(cl["free"][ci]), 6),
                "expected_closure_kcal_mol": round(exp[ci], 6) if exp[ci] else "",
                "closure_over_expected": round(abs(cl["ddg"][ci]) / exp[ci], 4)
                if exp[ci] else "",
                "abs_closure_permuted_kcal_mol": round(med_perm[ci], 6),
                "edges": ">".join(f"{f}->{t}" for _e, f, t in basis[ci]),
            })
    _write(a.cycles, cyc_rows,
           ["arm", "replicate", "cycle_index", "cycle_length", "closure_kcal_mol",
            "abs_closure_kcal_mol", "bound_closure_kcal_mol", "free_closure_kcal_mol",
            "abs_free_closure_kcal_mol", "expected_closure_kcal_mol",
            "closure_over_expected", "abs_closure_permuted_kcal_mol", "edges"])
    say(f"wrote {a.cycles}: {len(cyc_rows)} cycle-arm-replicates")

    # ---- the paired table: one cycle, both arms beside each other -----------
    by = {(r["arm"], r["replicate"], r["cycle_index"]): r for r in cyc_rows}
    rng = np.random.default_rng(a.seed)
    prows = []
    for ci in range(len(basis)):
        d = {"cycle_index": ci, "cycle_length": len(basis[ci]),
             "random_control": float(rng.uniform())}
        spreads = []
        for arm in ARMS:
            v = [abs(by[(arm, rep, ci)]["closure_kcal_mol"]) for rep in range(1, a.reps + 1)]
            f = [abs(by[(arm, rep, ci)]["free_closure_kcal_mol"]) for rep in range(1, a.reps + 1)]
            d[f"abs_closure_{arm}"] = float(np.mean(v))
            d[f"abs_free_closure_{arm}"] = float(np.mean(f))
            d[f"range_{arm}"] = float(max(v) - min(v))
            spreads.append(max(v) - min(v))
        d["improvement"] = d["abs_closure_gcmc_off"] - d["abs_closure_gcmc_on"]
        d["abs_improvement"] = abs(d["improvement"])
        d["free_improvement"] = (d["abs_free_closure_gcmc_off"]
                                 - d["abs_free_closure_gcmc_on"])
        d["abs_free_improvement"] = abs(d["free_improvement"])
        d["within_arm_spread"] = float(max(spreads))
        d["abs_closure_permuted"] = float(np.mean(
            [by[(arm, rep, ci)]["abs_closure_permuted_kcal_mol"]
             for arm in ARMS for rep in range(1, a.reps + 1)]))
        prows.append(d)
    pcols = ["cycle_index", "cycle_length", "abs_closure_gcmc_on",
             "abs_closure_gcmc_off", "improvement", "abs_improvement",
             "range_gcmc_on", "range_gcmc_off", "within_arm_spread",
             "abs_free_closure_gcmc_on", "abs_free_closure_gcmc_off",
             "free_improvement", "abs_free_improvement",
             "abs_closure_permuted", "random_control"]
    _write(a.cycle_pairs, prows, pcols)
    say(f"wrote {a.cycle_pairs}: {len(prows)} cycles, "
        f"averaged over {a.reps} replicates within each arm")

    # ---- the summary, per arm-replicate and per arm -------------------------
    srows = []
    for arm, rep in cells + [(arm, "all") for arm in ARMS]:
        if rep == "all":
            v = [r["abs_closure_kcal_mol"] for r in cyc_rows if r["arm"] == arm]
            ratios = [r["closure_over_expected"] for r in cyc_rows
                      if r["arm"] == arm and r["closure_over_expected"] != ""]
            c2 = float(np.mean([chi2[(arm, k)] for k in range(1, a.reps + 1)]))
        else:
            v = [r["abs_closure_kcal_mol"] for r in cyc_rows
                 if r["arm"] == arm and r["replicate"] == rep]
            ratios = [r["closure_over_expected"] for r in cyc_rows
                      if r["arm"] == arm and r["replicate"] == rep
                      and r["closure_over_expected"] != ""]
            c2 = chi2[(arm, rep)]
        srows.append({
            "scope": f"{arm}-rep{rep}" if rep != "all" else f"{arm}-pooled",
            "arm": arm, "replicate": rep,
            # TWO COUNTS, BECAUSE THEY DIFFER AND ONE OF THEM SETS THE INTERVAL.
            # A pooled row summarises three replicates of every cycle, so it has
            # three times as many observations as the design has independent
            # units. Reporting the larger under a name like `n_cycles` is how a
            # reader concludes the interval rests on 54 independent things when
            # it rests on 18.
            "n_observations": len(v),
            "n_independent_cycles": len(basis),
            # The basis size, carried in the table so a figure naming its
            # dataset reads the number rather than being told it. The paired
            # free-energy table can be wider than this: an edge missing from one
            # replicate still pairs in the others but cannot enter a basis every
            # arm-replicate is scored on.
            "n_edges_in_basis": len(common),
            "n_ligands_in_basis": len(nodes),
            "median_abs_closure_kcal_mol": round(float(np.median(v)), 4),
            "p25_abs_closure": round(float(np.percentile(v, 25)), 4),
            "p75_abs_closure": round(float(np.percentile(v, 75)), 4),
            "max_abs_closure_kcal_mol": round(float(np.max(v)), 4),
            "rms_closure_kcal_mol": round(float(np.sqrt(np.mean(np.square(v)))), 4),
            "chi2_reduced": round(c2, 3),
            "median_closure_over_expected": round(float(np.median(ratios)), 3)
            if ratios else "",
            "median_abs_closure_permuted": round(float(np.median(perm_pooled[arm])), 4),
        })
    _write(a.summary, srows, list(srows[0].keys()))
    say(f"wrote {a.summary}: {len(srows)} rows")
    _write(a.quarantine, quarantine, ["arm", "replicate", "edge", "reason"])
    say(f"wrote {a.quarantine}: {len(quarantine)} refused runs")

    # ---- the verdict --------------------------------------------------------
    say()
    say("=" * 78)
    say(f"CYCLE CLOSURE, GCMC ON AGAINST GCMC OFF, {len(basis)} INDEPENDENT CYCLES")
    say("=" * 78)
    say(f"{'scope':22} {'obs':>4} {'cyc':>4} {'median|res|':>12} {'IQR':>16} "
        f"{'max':>8} {'chi2_red':>9} {'obs/exp':>8}")
    say(f"{'':22} {'':>4} {'':>4}   (obs = values summarised; cyc = INDEPENDENT "
        f"CYCLES, which is what every interval resamples)")
    for s in srows:
        say(f"{s['scope']:22} {s['n_observations']:>4} "
            f"{s['n_independent_cycles']:>4} "
            f"{s['median_abs_closure_kcal_mol']:>12.3f} "
            f"[{s['p25_abs_closure']:>6.3f},{s['p75_abs_closure']:>6.3f}] "
            f"{s['max_abs_closure_kcal_mol']:>8.3f} {s['chi2_reduced']:>9.1f} "
            f"{s['median_closure_over_expected']:>8}")

    on = [r["abs_closure_gcmc_on"] for r in prows]
    off = [r["abs_closure_gcmc_off"] for r in prows]
    imp = [r["improvement"] for r in prows]
    k, n, p = sign_test(imp)
    ci = boot_median(imp, a.seed)
    say()
    say(f"PAIRED CLOSURE, |off| minus |on|, positive means GCMC closes better")
    say(f"  median  {np.median(imp):+.4f} kcal/mol"
        + (f"  95% CI [{ci[0]:+.4f}, {ci[1]:+.4f}], resampling unit = cycle, "
           f"n = {len(prows)}" if ci else ""))
    say(f"  sign test {k} of {n} cycles favour GCMC, p = {p:.4g} "
        f"(the floor at {n} cycles is {2 / 2 ** n:.2e})")
    r2 = r_squared(on, off)
    say(f"  R squared between the two arms' per-cycle |closure|: "
        + (f"{r2:.4f}" if r2 is not None else "undefined"))

    fimp = [r["free_improvement"] for r in prows]
    fk, fn, fp = sign_test(fimp)
    fci = boot_median(fimp, a.seed)
    say()
    say("THE FREE-LEG NULL. Neither arm runs GCMC in the free leg, so this "
        "difference is seed noise by construction.")
    say(f"  median  {np.median(fimp):+.4f} kcal/mol"
        + (f"  95% CI [{fci[0]:+.4f}, {fci[1]:+.4f}]" if fci else "")
        + f", sign test {fk} of {fn}, p = {fp:.4g}")
    say(f"  median |free-leg difference| {np.median([abs(x) for x in fimp]):.4f} "
        f"against median |binding difference| "
        f"{np.median([abs(x) for x in imp]):.4f} kcal/mol")

    say()
    say("THE PERMUTATION NULL. Edge free energies dealt onto the same topology "
        f"in random order, {a.n_perm} draws per arm-replicate.")
    for arm in ARMS:
        real = [r["abs_closure_kcal_mol"] for r in cyc_rows if r["arm"] == arm]
        say(f"  {arm:9} real median |closure| {np.median(real):.4f} against a "
            f"permuted {np.median(perm_pooled[arm]):.4f} kcal/mol, "
            f"ratio {np.median(real) / np.median(perm_pooled[arm]):.3f}")
    say("  A ratio well below 1 says the network carries real thermodynamic "
        "consistency; a ratio near 1 says its cycles close no better than a "
        "shuffle of the same numbers.")

    say()
    say("THE WITHIN-ARM REPLICATE NULL, the same cycles rerun under one protocol.")
    for arm in ARMS:
        rr = [r[f"range_{arm}"] for r in prows]
        say(f"  {arm:9} median within-arm range of |closure| over {a.reps} "
            f"replicates: {np.median(rr):.4f} kcal/mol")
    say(f"  median |between-arm change| {np.median([abs(x) for x in imp]):.4f} "
        f"kcal/mol. A between-arm change no larger than the within-arm range is "
        f"the seed, not the sampler.")
    bigger = sum(1 for r in prows if r["abs_improvement"] > r["within_arm_spread"])
    say(f"  {bigger} of {len(prows)} cycles move MORE between arms than between "
        f"replicates of one arm")

    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


def _write(path, rows, cols):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    sys.exit(main())
