"""Pair the two arms edge by edge, and read the difference against the noise.

## What is being compared, and what is not

Each edge is run twice through the SAME pipeline, config, engine and bound
frames. The only difference is whether Loch's GCMCSampler is active in each of
the eleven bound-leg lambda windows. The free leg never uses GCMC in either arm,
so it is an internal control: a free-leg difference between arms is sampling
noise by construction, and it bounds what a bound-leg difference has to exceed
to mean anything. That control is now COMPUTED rather than only described: the
two legs are read off `bound_pmf` and `free_pmf`, whose difference reproduces
the reported `relative_binding_free_energy` exactly and whose uncertainties
combine in quadrature to the reported one.

## The edge universe, six or all of them

Given `--manifest`, every edge the campaign declares is paired, and
`--selection` then supplies only the role and the hydration change for the six
that were chosen on it. Without `--manifest` the six are the whole universe,
which is what the original bench ran. The six-edge claims G2 and G4 are
unaffected either way, because `hydration_z` exists for those six and for no
other edge, and a claim whose column is empty on a row drops that row.

## The arm is verified, and now so is the config

Every accepted run has its bound-leg `signature.gcmc` read back and matched
against the directory it was filed under. `--config-sha` adds the second half of
that test: the two arms are supposed to differ in `FEP_GCMC` and in nothing
else, and the config digest is what says so. The settings-sweep arms live in the
same tree under their own directory names and carry different digests, so
without this check a mis-filed sweep run would enter the comparison looking like
a baseline.

## The noise floor, which is not optional context

Three replicates of one protocol on this network gave a median per-edge range of
0.33 kcal/mol, a 90th percentile of 1.69 and a worst edge of 12.18, while the
median MBAR uncertainty is 0.069. The formal error understates reproducibility by
about a factor of five at the median and by two orders of magnitude on the worst
edge. So an arm difference is reported here against the WITHIN-ARM replicate
range, never against the MBAR uncertainty, and a difference smaller than the
range is reported as not measurable rather than as zero.

## The contrast that is the experiment

Three edges were chosen at the top of the endpoint hydration-change distribution
and three at the bottom, before anything ran. A GCMC effect that appears on the
high edges and not the nulls is a mechanism result. One that appears equally on
both is an artefact of adding 45 ghost waters to the system. A pooled mean over
all six answers neither question, so it is not the headline here.

At six edges the sign test can reach p = 2/64 = 0.031 at best, and only if every
edge moves the same way. That ceiling is stated in the output so a p value near
it is not mistaken for strength it cannot have.
"""

import argparse, csv, itertools, json, math, re, sys
from pathlib import Path

import numpy as np

ARMS = ("gcmc_off", "gcmc_on")
GCMC_KEYS = ["gcmc_bulk_sampling_probability", "gcmc_excess_chemical_potential",
             "gcmc_num_waters", "gcmc_radius", "gcmc_selection",
             "gcmc_standard_volume"]
EXPT_RANGE_KCAL = 3.97


def parse_energy(v):
    if not isinstance(v, (list, tuple)) or len(v) != 2:
        return None
    out = []
    for s in v:
        m = re.match(r"^\s*(-?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)\s*kcal/mol\s*$", str(s))
        if not m:
            return None
        out.append(float(m.group(1)))
    return tuple(out)


def leg_energy(j, leg):
    """The last point of a leg's PMF, which is that leg's own free energy.

    `bound_pmf[-1] - free_pmf[-1]` reproduces `relative_binding_free_energy`
    exactly on every run checked, and the two legs quoted uncertainties combine
    in quadrature to the reported one. THE FREE LEG IS THE INTERNAL CONTROL:
    neither arm runs GCMC in it, so an on-minus-off free-leg difference is seed
    noise by construction and bounds what a bound-leg difference must exceed.
    """
    pmf = j.get(f"{leg}_pmf")
    if not isinstance(pmf, (list, tuple)) or not pmf:
        return None, None
    tail = pmf[-1]
    if not isinstance(tail, (list, tuple)) or len(tail) < 3:
        return None, None
    try:
        return (float(str(tail[1]).split()[0]), float(str(tail[2]).split()[0]))
    except (ValueError, IndexError):
        return None, None


def read_run(root: Path, arm: str, rep: int, edge: str, say, config_sha=None):
    """One edge of one arm-replicate, with its arm VERIFIED from the run's own
    signature rather than from the directory it was filed under.

    `config_sha`, when given, additionally refuses any run whose config digest
    is not the one the comparison is supposed to hold constant. The two arms
    differ in FEP_GCMC and in nothing else, and the digest is what says so; the
    settings-sweep arms in the same tree carry different digests and would
    otherwise be indistinguishable from the baseline by directory alone.
    """
    d = root / arm / f"rep{rep}" / edge
    a = d / "analysis.json"
    if not a.exists():
        return None
    j = json.loads(a.read_text())
    if j.get("status") != "completed":
        return None
    val = parse_energy(j.get("relative_binding_free_energy"))
    if val is None:
        say(f"  REFUSED {arm} rep{rep} {edge}: unparseable free energy")
        return None

    marker = d / "bound" / "fep_leg.complete.json"
    if not marker.exists():
        say(f"  REFUSED {arm} rep{rep} {edge}: no bound-leg marker, arm unverifiable")
        return None
    sig = json.loads(marker.read_text()).get("signature", {})
    want = (arm == "gcmc_on")
    if bool(sig.get("gcmc")) != want:
        say(f"  REFUSED {arm} rep{rep} {edge}: filed as {arm} but the run "
            f"recorded gcmc={sig.get('gcmc')!r}")
        return None
    if want and any(sig.get(k) in (None, "") for k in GCMC_KEYS):
        say(f"  REFUSED {arm} rep{rep} {edge}: gcmc on with null parameters")
        return None
    if config_sha and sig.get("config_sha256") != config_sha:
        say(f"  REFUSED {arm} rep{rep} {edge}: config digest "
            f"{str(sig.get('config_sha256'))[:8]} is not the comparison's "
            f"{config_sha[:8]}")
        return None

    bound, bound_unc = leg_energy(j, "bound")
    free, free_unc = leg_energy(j, "free")
    if bound is None or free is None:
        say(f"  REFUSED {arm} rep{rep} {edge}: a leg PMF would not parse, so the "
            f"free-leg control cannot be computed for it")
        return None

    return {"ddg": val[0], "unc": val[1],
            "bound": bound, "bound_unc": bound_unc,
            "free": free, "free_unc": free_unc,
            "config_sha256": sig.get("config_sha256", ""),
            "submitted": marker.stat().st_mtime,
            "overlap": j.get("bound_adjacent_overlap_minimum"),
            "free_overlap": j.get("free_adjacent_overlap_minimum")}


def submission_break(subs):
    """Where one submission ends and the next begins, or nowhere.

    Returns `(cut_time, n_before, gap_hours, next_gap_hours)`, with `cut_time`
    0.0 when the times do not separate into two submissions.

    A FIXED OFFSET WAS TRIED FIRST AND WAS WRONG. Taking the pooled median minus
    twelve hours marked 26 edges as belonging to the earlier bench where 6 do,
    because the two arms ran on different days and the pooled median fell inside
    one arm's array runs. What does separate is each arm's own largest gap: 35.6
    hours against a next-largest of 3.27 in `gcmc_on`, 72.8 against 1.76 in
    `gcmc_off`. Both conditions are required, absolute length and dominance over
    every other gap, so that a quiet night on the queue is not read as a second
    submission. Where they are not met this refuses to split, which is the
    correct answer for a campaign submitted all at once.
    """
    subs = sorted(subs)
    gaps = sorted(((subs[i + 1] - subs[i], i) for i in range(len(subs) - 1)),
                  reverse=True)
    if len(gaps) < 2:
        return 0.0, 0, 0.0, 0.0
    (g0, i0), (g1, _) = gaps[0], gaps[1]
    if g0 >= 6 * 3600 and g0 >= 4 * max(g1, 1.0):
        return subs[i0] + g0 / 2, i0 + 1, g0 / 3600, g1 / 3600
    return 0.0, 0, g0 / 3600, g1 / 3600


def sign_test(diffs):
    """Two-sided exact binomial on the signs, ignoring exact zeros."""
    d = [x for x in diffs if x != 0]
    n = len(d)
    if n == 0:
        return 0, 0, 1.0
    k = sum(1 for x in d if x > 0)
    tail = lambda m: sum(math.comb(n, i) for i in range(m + 1)) / 2 ** n
    p = min(1.0, 2 * tail(min(k, n - k)))
    return k, n, p


def r_squared(xs, ys):
    """Square of the Pearson correlation, or None where it is undefined.

    None rather than 0.0 against a constant column: 0.0 reads as "no
    relationship", which is a conclusion, and there is no answer to report.
    """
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


def boot_ci(vals, seed=0, n=10000):
    if len(vals) < 3:
        return None
    rng = np.random.default_rng(seed)
    v = np.asarray(vals, float)
    stats = np.median(rng.choice(v, size=(n, len(v)), replace=True), axis=1)
    return float(np.percentile(stats, 2.5)), float(np.percentile(stats, 97.5))


def selftest() -> int:
    """Two-sided on the two estimators that carry a verdict."""
    ok = True
    k, n, p = sign_test([1, 1, 1, 1, 1, 1])
    print(f"  six edges all one way : {k}/{n} p={p:.4f}  (the design's floor, 2/64)")
    if abs(p - 2 / 64) > 1e-9:
        print("    FAIL: the exact binomial floor is wrong"); ok = False
    k, n, p = sign_test([1, -1, 1, -1, 1, -1])
    print(f"  six edges split evenly: {k}/{n} p={p:.4f}  (must be 1.0)")
    if p < 0.99:
        print("    FAIL: an even split was called significant"); ok = False
    lo, hi = boot_ci([0.0] * 6)
    print(f"  zero differences      : CI [{lo:.3f}, {hi:.3f}]  (must be degenerate at 0)")
    if abs(lo) > 1e-9 or abs(hi) > 1e-9:
        print("    FAIL"); ok = False
    lo, hi = boot_ci([1.0, 1.1, 0.9, 1.2, 0.8, 1.05])
    print(f"  differences near 1.0  : CI [{lo:.3f}, {hi:.3f}]  (must exclude 0)")
    if lo <= 0:
        print("    FAIL: a clear offset was not resolved"); ok = False

    # The floor at the size the 48-edge network has, so a p value is read
    # against what this design could reach rather than against 0.05.
    k, n, p = sign_test([1.0] * 48)
    print(f"  48 edges all one way  : p = {p:.3e}  (the floor, 2/2^48)")
    if abs(p - 2 / 2 ** 48) > 1e-20:
        print("    FAIL: the exact binomial floor is wrong at 48 edges"); ok = False

    xs = [1.0, 2, 3, 4, 5]
    print(f"  R2 of y = 2x          : {r_squared(xs, [2 * x for x in xs]):.3f}  (want 1.0)")
    if abs(r_squared(xs, [2 * x for x in xs]) - 1.0) > 1e-9:
        print("    FAIL"); ok = False
    if r_squared(xs, [1.0] * 5) is not None:
        print("    FAIL: R2 against a constant returned a number"); ok = False

    # THE LEG DECOMPOSITION, which the free-leg control is built on.
    good = {"bound_pmf": [[0.0, "0.0 kcal/mol", "0.0 kcal/mol"],
                          [1.0, "-16.1100 kcal/mol", "0.1681 kcal/mol"]],
            "free_pmf": [[0.0, "0.0 kcal/mol", "0.0 kcal/mol"],
                         [1.0, "-16.0176 kcal/mol", "0.1386 kcal/mol"]]}
    b, bu = leg_energy(good, "bound")
    f, fu = leg_energy(good, "free")
    print(f"  leg decomposition     : bound {b} free {f}, bound-free "
          f"{b - f:+.4f}  (want -0.0924, the reported ddG)")
    if abs((b - f) - (-0.0924)) > 1e-9:
        print("    FAIL: the legs do not reproduce the reported free energy"); ok = False
    if abs(math.hypot(bu, fu) - 0.2179) > 5e-4:
        print("    FAIL: the leg uncertainties do not combine in quadrature"); ok = False
    if leg_energy({"bound_pmf": []}, "bound") != (None, None):
        print("    FAIL: an empty PMF returned a number"); ok = False
    if leg_energy({"bound_pmf": [[1.0, "nonsense", "x"]]}, "bound") != (None, None):
        print("    FAIL: an unparseable PMF returned a number"); ok = False

    # THE SUBMISSION BREAK, two-sided. A fixed offset was used here first and
    # misclassified 26 edges as bench where 6 are, so both directions are
    # asserted: a clean two-cluster case must split at the right place, and a
    # campaign submitted all at once must refuse to split at all.
    H = 3600.0
    two = [0, 1 * H, 2 * H, 3 * H, 4 * H, 5 * H,
           41 * H, 42 * H, 44 * H, 45 * H, 48 * H, 51 * H]
    cut, n, g0, g1 = submission_break(two)
    print(f"  two submissions       : {n} before the break, gap {g0:.0f} h, "
          f"next {g1:.0f} h  (want 6)")
    if n != 6 or not cut:
        print("    FAIL: a clean two-cluster split was not found"); ok = False
    one = [i * H for i in range(12)]
    cut, n, g0, g1 = submission_break(one)
    print(f"  one submission        : {n} before the break, gap {g0:.0f} h  (want 0)")
    if cut or n:
        print("    FAIL: an evenly spaced campaign was split in two"); ok = False
    # A long but NOT dominant gap is a quiet queue, not a second submission.
    quiet = [0, 8 * H, 16 * H, 24 * H, 32 * H, 47 * H]
    cut, n, g0, g1 = submission_break(quiet)
    print(f"  a quiet queue         : {n} before the break, gap {g0:.0f} h, "
          f"next {g1:.0f} h  (want 0)")
    if cut or n:
        print("    FAIL: a long gap that no other gap is dwarfed by was split"); ok = False

    # THE ARM VERIFICATION, two-sided, on a fixture written to disk. This is the
    # one check the comparison cannot survive without: `fep_leg.slurm` defaulted
    # an unset FEP_GCMC to ON while every README said off, so a run's arm has
    # depended on how it was submitted rather than on where it was filed.
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)

        def fixture(arm, gcmc, cfg="aaaa", nulls=False):
            d = root / arm / "rep1" / "e1"
            (d / "bound").mkdir(parents=True, exist_ok=True)
            (d / "analysis.json").write_text(json.dumps(
                {"status": "completed",
                 "relative_binding_free_energy": ["-0.0924 kcal/mol", "0.2179 kcal/mol"],
                 **good}))
            sig = {"gcmc": gcmc, "config_sha256": cfg}
            if gcmc and not nulls:
                sig.update({k: 1 for k in GCMC_KEYS})
            elif gcmc:
                sig.update({k: None for k in GCMC_KEYS})
            (d / "bound" / "fep_leg.complete.json").write_text(
                json.dumps({"signature": sig}))

        fixture("gcmc_on", True)
        r = read_run(root, "gcmc_on", 1, "e1", lambda s: None, "aaaa")
        print(f"  a matching run        : {'accepted' if r else 'REFUSED'}  (want accepted)")
        if not r:
            print("    FAIL: a correctly filed run was refused"); ok = False

        fixture("gcmc_on", False)
        r = read_run(root, "gcmc_on", 1, "e1", lambda s: None, "aaaa")
        print(f"  filed on, recorded off: {'accepted' if r else 'REFUSED'}  (want REFUSED)")
        if r:
            print("    FAIL: a mis-filed run entered the comparison"); ok = False

        fixture("gcmc_off", True)
        r = read_run(root, "gcmc_off", 1, "e1", lambda s: None, "aaaa")
        print(f"  filed off, recorded on: {'accepted' if r else 'REFUSED'}  (want REFUSED)")
        if r:
            print("    FAIL: a GCMC run entered the control arm"); ok = False

        fixture("gcmc_on", True, cfg="bbbb")
        r = read_run(root, "gcmc_on", 1, "e1", lambda s: None, "aaaa")
        print(f"  a foreign config      : {'accepted' if r else 'REFUSED'}  (want REFUSED)")
        if r:
            print("    FAIL: a run under another config entered the comparison"); ok = False

        fixture("gcmc_on", True, nulls=True)
        r = read_run(root, "gcmc_on", 1, "e1", lambda s: None, "aaaa")
        print(f"  gcmc on, null settings: {'accepted' if r else 'REFUSED'}  (want REFUSED)")
        if r:
            print("    FAIL: GCMC with no parameters was accepted as GCMC"); ok = False

    print("selftest PASS" if ok else "selftest FAIL")
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", default="data/runs")
    ap.add_argument("--selection", default="data/edge_selection.csv")
    ap.add_argument("--manifest", default=None,
                    help="TSV of every edge the campaign declares. Given, it is "
                         "the edge universe and --selection supplies only role "
                         "and hydration_z for the six chosen edges.")
    ap.add_argument("--config-sha", default=None,
                    help="refuse any run whose config digest is not this one")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--pairs"); ap.add_argument("--edges")
    ap.add_argument("--quarantine")
    ap.add_argument("--report"); ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        return selftest()

    lines = []
    def say(s):
        print(s); lines.append(s)

    sel = {r["edge"]: r for r in csv.DictReader(open(a.selection, newline=""))}
    root = Path(a.runs)
    if a.manifest:
        universe = [r["edge_id"] for r in
                    csv.DictReader(open(a.manifest, newline=""), delimiter="\t")]
        say(f"{len(universe)} edges declared in {a.manifest}; "
            f"{len(sel)} of them carry a hydration_z from {a.selection}")
    else:
        universe = list(sel)
        say(f"six edges declared in {a.selection}")
    say(f"{a.reps} replicates per arm"
        + (f"; config digest pinned to {a.config_sha[:8]}" if a.config_sha else ""))

    def role_of(e):
        return sel[e]["role"] if e in sel else "unselected"

    def hz_of(e):
        return float(sel[e]["hydration_z"]) if e in sel else ""

    quarantine, got = [], {}
    for arm, rep, edge in itertools.product(ARMS, range(1, a.reps + 1), universe):
        msgs = []
        r = read_run(root, arm, rep, edge, msgs.append, a.config_sha)
        for m in msgs:
            say(m)
            quarantine.append({"arm": arm, "replicate": rep, "edge": edge,
                               "reason": m.strip().split(": ", 1)[-1]})
        if r:
            got[(arm, rep, edge)] = r
    for arm in ARMS:
        n = sum(1 for k in got if k[0] == arm)
        say(f"  {arm:9} {n} of {len(universe) * a.reps} edge-replicates accepted")
    if a.quarantine:
        with open(a.quarantine, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["arm", "replicate", "edge", "reason"])
            w.writeheader(); w.writerows(quarantine)
        say(f"wrote {a.quarantine}: {len(quarantine)} refused runs")
    if not got:
        say("nothing accepted yet; writing empty tables so the rule is complete")

    # The six edges of the earlier bench were submitted separately from the
    # arrays that ran the other 45. Same config digest, same source digests,
    # different submission, so provenance is recorded per row and checked
    # rather than assumed away.
    #
    # THE SPLIT IS FOUND, NOT ASSUMED, and it REFUSES TO SPLIT when the data
    # does not separate. A fixed offset from the median was tried first and
    # misclassified 26 edges as bench where 6 are, because the two arms ran on
    # different days and the pooled median fell inside one arm's array runs.
    # What does separate is the largest gap in each arm's own submission times:
    # 35.6 h against a next-largest of 3.27 h in `gcmc_on`, 72.8 h against 1.76 h
    # in `gcmc_off`. A gap has to be both long in absolute terms and much longer
    # than every other gap before it is read as two submissions rather than a
    # quiet night on the queue.
    bench_cut = {}
    for arm in ARMS:
        subs = [r["submitted"] for k, r in got.items() if k[0] == arm]
        cut, n_before, g0, g1 = submission_break(subs)
        bench_cut[arm] = cut
        if cut:
            say(f"  {arm}: {n_before} of {len(subs)} runs sit before a "
                f"{g0:.1f} h break in submission, against a next-largest gap of "
                f"{g1:.2f} h; those are the earlier bench")
        else:
            say(f"  {arm}: no separable submission clusters (largest gap "
                f"{g0:.2f} h, next {g1:.2f} h); no run is marked as bench")

    prows = []
    for edge in universe:
        for rep in range(1, a.reps + 1):
            off, on = got.get(("gcmc_off", rep, edge)), got.get(("gcmc_on", rep, edge))
            if not (off and on):
                continue
            prows.append({"edge": edge, "role": role_of(edge), "replicate": rep,
                          "ddg_off": off["ddg"], "unc_off": off["unc"],
                          "ddg_on": on["ddg"], "unc_on": on["unc"],
                          "diff": on["ddg"] - off["ddg"],
                          "dg_bound_off": off["bound"], "dg_bound_on": on["bound"],
                          "dg_free_off": off["free"], "dg_free_on": on["free"],
                          "diff_bound": on["bound"] - off["bound"],
                          "diff_free": on["free"] - off["free"],
                          "overlap_off": off["overlap"], "overlap_on": on["overlap"],
                          "free_overlap_off": off["free_overlap"],
                          "free_overlap_on": on["free_overlap"],
                          "is_bench": int(
                              off["submitted"] < bench_cut["gcmc_off"]
                              or on["submitted"] < bench_cut["gcmc_on"])})
    with open(a.pairs, "w", newline="") as fh:
        cols = ["edge", "role", "replicate", "ddg_off", "unc_off", "ddg_on",
                "unc_on", "diff", "dg_bound_off", "dg_bound_on", "dg_free_off",
                "dg_free_on", "diff_bound", "diff_free", "overlap_off",
                "overlap_on", "free_overlap_off", "free_overlap_on", "is_bench"]
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(prows)
    say(f"wrote {a.pairs}: {len(prows)} paired edge-replicates")

    rng = np.random.default_rng(a.seed)
    erows = []
    for edge in sorted(universe,
                       key=lambda e: (-float(sel[e]["hydration_z"]) if e in sel
                                      else float("inf"), e)):
        d = {"edge": edge, "role": role_of(edge),
             "hydration_z": hz_of(edge),
             "random_control": float(rng.uniform()),
             "is_bench": int(any(r["edge"] == edge and r["is_bench"] for r in prows))}
        means, fmeans, ranges = {}, {}, []
        for arm in ARMS:
            v = [got[(arm, r, edge)]["ddg"] for r in range(1, a.reps + 1)
                 if (arm, r, edge) in got]
            f = [got[(arm, r, edge)]["free"] for r in range(1, a.reps + 1)
                 if (arm, r, edge) in got]
            d[f"n_{arm}"] = len(v)
            d[f"ddg_{arm}_mean"] = float(np.mean(v)) if v else ""
            d[f"range_{arm}"] = float(max(v) - min(v)) if len(v) > 1 else ""
            means[arm] = np.mean(v) if v else None
            fmeans[arm] = np.mean(f) if f else None
            if len(v) > 1:
                ranges.append(max(v) - min(v))
        if means["gcmc_off"] is not None and means["gcmc_on"] is not None:
            d["arm_diff"] = float(means["gcmc_on"] - means["gcmc_off"])
            d["abs_arm_diff"] = abs(d["arm_diff"])
            # The free leg has no GCMC in either arm, so this difference is the
            # seed and nothing else. It is the scale `arm_diff` has to beat.
            d["free_arm_diff"] = float(fmeans["gcmc_on"] - fmeans["gcmc_off"])
            d["abs_free_arm_diff"] = abs(d["free_arm_diff"])
        else:
            d["arm_diff"] = d["abs_arm_diff"] = ""
            d["free_arm_diff"] = d["abs_free_arm_diff"] = ""
        d["replicate_range"] = float(max(ranges)) if ranges else ""
        erows.append(d)
    with open(a.edges, "w", newline="") as fh:
        cols = ["edge", "role", "hydration_z", "random_control", "is_bench",
                "n_gcmc_off", "n_gcmc_on", "ddg_gcmc_off_mean", "ddg_gcmc_on_mean",
                "range_gcmc_off", "range_gcmc_on", "arm_diff", "abs_arm_diff",
                "free_arm_diff", "abs_free_arm_diff", "replicate_range"]
        w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(erows)
    say(f"wrote {a.edges}: {len(erows)} edges")

    complete = [r for r in erows if r["abs_arm_diff"] != ""]
    if not complete:
        say(""); say("no edge has both arms yet; no verdict is available")
        if a.report:
            Path(a.report).write_text("\n".join(lines) + "\n")
        return 0

    say("")
    say(f"{'edge':22} {'role':10} {'z':>5} {'off':>8} {'on':>8} {'diff':>8} "
        f"{'free diff':>10} {'rep range':>10}")
    for r in complete:
        rr = r["replicate_range"] if r["replicate_range"] != "" else float("nan")
        hz = r["hydration_z"] if r["hydration_z"] != "" else float("nan")
        say(f"{r['edge']:22} {r['role']:10} {hz:>5.2f} "
            f"{r['ddg_gcmc_off_mean']:>+8.3f} {r['ddg_gcmc_on_mean']:>+8.3f} "
            f"{r['arm_diff']:>+8.3f} {r['free_arm_diff']:>+10.3f} {rr:>10.3f}")

    diffs = [r["arm_diff"] for r in complete]
    k, n, p = sign_test(diffs)
    ci = boot_ci(diffs, a.seed)
    say("")
    say(f"paired difference, GCMC on minus off, over {n} edges")
    say(f"  median  {np.median(diffs):+.3f} kcal/mol"
        + (f"  95% CI [{ci[0]:+.3f}, {ci[1]:+.3f}], resampling unit = edge" if ci else ""))
    say(f"  sign test {k} of {n} positive, p = {p:.4g}"
        f"   (the floor at {n} edges is {2/2**n:.3g})")
    r2 = r_squared([r["ddg_gcmc_on_mean"] for r in complete],
                   [r["ddg_gcmc_off_mean"] for r in complete])
    say(f"  R squared between the arms' per-edge free energies: "
        + (f"{r2:.4f}" if r2 is not None else "undefined"))

    # THE FREE-LEG NULL. No GCMC in either arm's free leg, so this is the seed.
    fdiffs = [r["free_arm_diff"] for r in complete]
    fk, fn, fp = sign_test(fdiffs)
    fci = boot_ci(fdiffs, a.seed)
    say("")
    say("the free leg, which has NO GCMC in either arm, on the same edges")
    say(f"  median  {np.median(fdiffs):+.3f} kcal/mol"
        + (f"  95% CI [{fci[0]:+.3f}, {fci[1]:+.3f}]" if fci else "")
        + f", sign test {fk} of {fn}, p = {fp:.4g}")
    say(f"  median |free-leg difference| {np.median([abs(x) for x in fdiffs]):.3f} "
        f"against median |binding difference| "
        f"{np.median([abs(x) for x in diffs]):.3f} kcal/mol. THE FIRST IS SEED "
        f"NOISE BY CONSTRUCTION, so the second has to beat it to mean anything.")

    # PROVENANCE. The bench edges ran under the same config digest as the
    # arrays; what is checked here is whether they also BEHAVE the same, since
    # an identical config does not guarantee an identical machine or queue.
    bench = [r for r in complete if r["is_bench"]]
    arrayed = [r for r in complete if not r["is_bench"]]
    if bench and arrayed:
        say("")
        say(f"provenance: {len(bench)} edges came from the earlier bench and "
            f"{len(arrayed)} from the arrays, all under one config digest")
        for name, key in (("|arm difference|", "abs_arm_diff"),
                          ("replicate range", "replicate_range")):
            b = [r[key] for r in bench if r[key] != ""]
            o = [r[key] for r in arrayed if r[key] != ""]
            if b and o:
                lo, hi = np.percentile(o, [5, 95])
                inside = sum(1 for x in b if lo <= x <= hi)
                say(f"  {name:16} bench median {np.median(b):.3f}, array median "
                    f"{np.median(o):.3f}; {inside} of {len(b)} bench edges lie "
                    f"inside the array arms' 5th to 95th percentile "
                    f"[{lo:.3f}, {hi:.3f}]")

    ranges = [r["replicate_range"] for r in complete if r["replicate_range"] != ""]
    if ranges:
        say(f"  median |difference| {np.median([abs(x) for x in diffs]):.3f} against a "
            f"median within-arm replicate range of {np.median(ranges):.3f} kcal/mol")
        bigger = sum(1 for r in complete
                     if r["replicate_range"] != "" and r["abs_arm_diff"] > r["replicate_range"])
        say(f"  {bigger} of {len(ranges)} edges move MORE between arms than between "
            f"replicates of one arm")

    for role in ("high", "null"):
        d = [r["arm_diff"] for r in complete if r["role"] == role]
        if d:
            say(f"  {role:4} edges: median {np.median(d):+.3f}, "
                f"median |diff| {np.median([abs(x) for x in d]):.3f} kcal/mol, n = {len(d)}")
    hi = [r["abs_arm_diff"] for r in complete if r["role"] == "high"]
    nu = [r["abs_arm_diff"] for r in complete if r["role"] == "null"]
    if hi and nu:
        say(f"  high minus null, median |difference|: "
            f"{np.median(hi) - np.median(nu):+.3f} kcal/mol. THIS IS THE EXPERIMENT: "
            f"a mechanism moves the high edges and leaves the nulls alone.")

    bad = [r["edge"] for r in complete
           if abs(r["ddg_gcmc_on_mean"]) > EXPT_RANGE_KCAL
           or abs(r["ddg_gcmc_off_mean"]) > EXPT_RANGE_KCAL]
    if bad:
        say(f"  UNPHYSICAL, beyond the {EXPT_RANGE_KCAL} kcal/mol series range: "
            f"{', '.join(bad)}")

    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
