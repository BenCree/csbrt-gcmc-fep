"""What the sampler cost, and what it bought per GPU-hour.

## The question

GCMC is not free. The comparison is only decidable if the price is stated in the
units a campaign is budgeted in, so this turns the bound-leg wall clock into two
numbers: the multiplier the sampler costs, and the change in cycle closure it
buys per extra GPU-hour.

## Why the bound leg alone

GCMC runs in the bound leg and nowhere else. SLURM accounting would time the
whole task including preparation and the free leg, and dividing two of those
would dilute the multiplier by however long the parts GCMC does not touch took.
`costs.sh` reads the somd2 log's own first and last timestamp per leg, which is
the only timing that makes the two arms comparable.

## What "bought" means, and the honest form of the answer

The benefit is the paired closure improvement, `|closure_off| - |closure_on|`,
in kcal/mol per independent cycle, and the price is the extra GPU-hours the on
arm spent over the off arm on the same edges. The ratio is therefore
kcal/mol per GPU-hour, per cycle.

IF THE IMPROVEMENT'S INTERVAL CONTAINS ZERO, THE RATIO IS NOT A RATE. It is
reported as an upper bound instead: the most the sampler could have bought at
the top of the interval, and the fact that the design cannot distinguish it from
nothing. An interval containing zero is UNRESOLVED, not absent, and a rate
quoted from its point estimate would be the third outcome silently folded into
the first.

Incomplete runs are excluded from the timing and counted in the report, because
a run still going reports the time so far and would drag the mean down.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

ARMS = ("gcmc_off", "gcmc_on")


def num(v):
    try:
        f = float(v)
        return f if f == f else None
    except (TypeError, ValueError):
        return None


def boot_median(vals, seed=0, n=10000):
    v = [x for x in vals if x is not None]
    if len(v) < 3:
        return None
    rng = np.random.default_rng(seed)
    a = np.asarray(v, float)
    s = np.median(rng.choice(a, size=(n, len(a)), replace=True), axis=1)
    return float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))


def rate_or_bound(improvements, extra_gpu_hours, seed=0):
    """What the sampler bought, or the most it could have bought.

    Returns `(kind, value, ci)` where `kind` is `"rate"` only when the
    improvement's interval excludes zero. THE BRANCH IS THE POINT. An interval
    containing zero is UNRESOLVED, not absent, and dividing its point estimate
    by a cost would turn "this design cannot tell the effect from zero" into a
    number with units, which is the third outcome folded silently into the
    first. Where it spans zero the honest answer is an upper bound: the most the
    top of the interval could represent per GPU-hour.
    """
    v = [x for x in improvements if x is not None]
    if len(v) < 3 or not extra_gpu_hours:
        return "undetermined", None, None
    med = float(np.median(v))
    ci = boot_median(v, seed)
    if ci is None:
        return "undetermined", None, None
    if ci[0] > 0 or ci[1] < 0:
        return "rate", med / extra_gpu_hours, ci
    return "upper_bound", max(abs(ci[0]), abs(ci[1])) / extra_gpu_hours, ci


def selftest() -> int:
    """Two-sided on the branch that decides whether a rate may be quoted."""
    ok = True
    rng = np.random.default_rng(0)

    clear = list(0.8 + rng.normal(0, 0.05, 20))
    kind, val, ci = rate_or_bound(clear, 100.0)
    print(f"  a clear improvement  : {kind}, {val:.5f} kcal/mol per GPU-hour, "
          f"CI [{ci[0]:+.3f}, {ci[1]:+.3f}]  (want rate)")
    if kind != "rate" or abs(val - 0.008) > 0.002:
        print("    FAIL: a resolved improvement did not produce a rate"); ok = False

    noisy = list(rng.normal(0, 1.0, 20))
    kind, val, ci = rate_or_bound(noisy, 100.0)
    print(f"  noise around zero    : {kind}, {val:.5f}, CI [{ci[0]:+.3f}, "
          f"{ci[1]:+.3f}]  (want upper_bound)")
    if kind != "upper_bound":
        print("    FAIL: an interval spanning zero was quoted as a rate"); ok = False

    harm = list(-0.8 + rng.normal(0, 0.05, 20))
    kind, val, ci = rate_or_bound(harm, 100.0)
    print(f"  a clear HARM         : {kind}, {val:.5f}  (want rate, negative)")
    if kind != "rate" or val >= 0:
        print("    FAIL: a resolved negative effect was not reported as one"); ok = False

    kind, val, ci = rate_or_bound([0.5, 0.5], 100.0)
    print(f"  two units only       : {kind}  (want undetermined)")
    if kind != "undetermined":
        print("    FAIL: an interval was invented from two observations"); ok = False

    kind, val, ci = rate_or_bound(clear, 0.0)
    print(f"  no extra cost        : {kind}  (want undetermined, never a divide by zero)")
    if kind != "undetermined":
        print("    FAIL: a rate was computed against zero cost"); ok = False

    print("selftest PASS" if ok else "selftest FAIL")
    return 0 if ok else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--costs", required=False)
    ap.add_argument("--cycle-pairs", required=False)
    ap.add_argument("--edges", required=False)
    ap.add_argument("--out", required=False)
    ap.add_argument("--report")
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    if a.selftest:
        return selftest()

    lines = []

    def say(s=""):
        print(s)
        lines.append(s)

    rows = list(csv.DictReader(open(a.costs, newline="")))
    cp = list(csv.DictReader(open(a.cycle_pairs, newline="")))
    say(f"{len(rows)} timed bound legs in {a.costs}")

    # Only the two arms of this comparison, and only completed legs.
    ours = [r for r in rows if r["arm"] in ARMS]
    done = [r for r in ours if r["complete"] == "yes" and num(r["bound_seconds"])]
    say(f"  {len(ours)} belong to the A/B arms, {len(done)} of those are complete; "
        f"{len(ours) - len(done)} still running and excluded from the timing")

    # PAIRED, on the edge-replicates both arms finished. An unpaired mean would
    # compare whichever edges each arm happened to get through, and edges differ
    # in size by more than the sampler changes the cost.
    t = {(r["arm"], r["replicate"], r["edge"]): float(r["bound_seconds"])
         for r in done}
    keys = {(k[1], k[2]) for k in t if k[0] == ARMS[0]} & \
           {(k[1], k[2]) for k in t if k[0] == ARMS[1]}
    say(f"  {len(keys)} edge-replicates timed in BOTH arms; the multiplier is "
        f"computed on those and on nothing else")

    out = []
    for arm in ARMS:
        v = [t[(arm, rep, e)] for rep, e in keys]
        allv = [float(r["bound_seconds"]) for r in done if r["arm"] == arm]
        out.append({"quantity": f"bound_leg_seconds_{arm}", "n": len(v),
                    "median": round(float(np.median(v)), 1) if v else "",
                    "mean": round(float(np.mean(v)), 1) if v else "",
                    "total_gpu_hours_all_complete_runs":
                        round(sum(allv) / 3600.0, 2) if allv else "",
                    "unit": "s"})

    ratios = [t[(ARMS[1], rep, e)] / t[(ARMS[0], rep, e)] for rep, e in keys
              if t[(ARMS[0], rep, e)] > 0]
    if not ratios:
        say("no edge-replicate is timed in both arms; the multiplier is not "
            "computable and no rate is reported")
        _write(a.out, out)
        if a.report:
            Path(a.report).write_text("\n".join(lines) + "\n")
        return 0

    mult = float(np.median(ratios))
    mci = boot_median(ratios, a.seed)
    extra_h = float(np.median([t[(ARMS[1], rep, e)] - t[(ARMS[0], rep, e)]
                               for rep, e in keys])) / 3600.0
    say()
    say("THE PRICE, bound leg only, paired per edge-replicate")
    for o in out:
        if o["n"]:
            say(f"  {o['quantity']:28} median {o['median']:>8.1f} s over "
                f"{o['n']} edge-replicates; {o['total_gpu_hours_all_complete_runs']} "
                f"GPU-hours across every complete run of that arm")
    say(f"  GCMC costs {mult:.3f}x the bound leg"
        + (f", 95% CI [{mci[0]:.3f}, {mci[1]:.3f}], resampling unit = "
           f"edge-replicate, n = {len(ratios)}" if mci else ""))
    say(f"  extra wall clock per edge-replicate: {extra_h:.3f} GPU-hours "
        f"(median of the paired difference)")

    out.append({"quantity": "gcmc_cost_multiplier", "n": len(ratios),
                "median": round(mult, 4),
                "mean": round(float(np.mean(ratios)), 4),
                "total_gpu_hours_all_complete_runs": "", "unit": "1"})
    out.append({"quantity": "extra_gpu_hours_per_edge_replicate", "n": len(keys),
                "median": round(extra_h, 4), "mean": "",
                "total_gpu_hours_all_complete_runs": "", "unit": "h"})

    # ---- what it bought -------------------------------------------------
    imp = [num(r["improvement"]) for r in cp]
    imp = [x for x in imp if x is not None]
    say()
    say("WHAT IT BOUGHT")
    if not imp:
        say("  no closure improvement is computed yet; nothing to price")
    else:
        med = float(np.median(imp))
        # The extra GPU-hours a whole arm spent, not one edge: a cycle's closure
        # is a property of the network, so the price of changing it is the price
        # of the runs the network is made of.
        n_edge_reps = len(keys)
        total_extra = sum(t[(ARMS[1], rep, e)] - t[(ARMS[0], rep, e)]
                          for rep, e in keys) / 3600.0
        kind, value, ci = rate_or_bound(imp, total_extra, a.seed)
        say(f"  median closure improvement {med:+.4f} kcal/mol per cycle"
            + (f", 95% CI [{ci[0]:+.4f}, {ci[1]:+.4f}], resampling unit = cycle, "
               f"n = {len(imp)}" if ci else ""))
        say(f"  the on arm spent {total_extra:.1f} extra GPU-hours over the off "
            f"arm on the {n_edge_reps} edge-replicates timed in both")
        if kind == "rate":
            say(f"  RATE: {value:+.2e} kcal/mol of closure per GPU-hour, per "
                f"cycle. The interval excludes zero, so this is a rate and not "
                f"a point estimate dressed as one.")
            out.append({"quantity": "closure_kcal_per_gpu_hour", "n": len(imp),
                        "median": value, "mean": "",
                        "total_gpu_hours_all_complete_runs": round(total_extra, 2),
                        "unit": "kcal/mol/h"})
        elif kind == "upper_bound":
            say(f"  THE IMPROVEMENT'S INTERVAL CONTAINS ZERO, so there is no rate "
                f"to quote. What this buys is UNRESOLVED, and the design bounds "
                f"it at {max(abs(ci[0]), abs(ci[1])):.4f} kcal/mol per cycle for "
                f"{total_extra:.1f} GPU-hours, which is {value:.2e} kcal/mol per "
                f"GPU-hour at the very top of the interval.")
            out.append({"quantity": "closure_kcal_per_gpu_hour_upper_bound",
                        "n": len(imp), "median": round(value, 10), "mean": "",
                        "total_gpu_hours_all_complete_runs": round(total_extra, 2),
                        "unit": "kcal/mol/h"})
        else:
            say(f"  too few cycles, or no measured extra cost, to price the "
                f"improvement at all; neither a rate nor a bound is reported")

    _write(a.out, out)
    say()
    say(f"wrote {a.out}: {len(out)} rows")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


def _write(path, rows):
    cols = ["quantity", "n", "median", "mean",
            "total_gpu_hours_all_complete_runs", "unit"]
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    sys.exit(main())
