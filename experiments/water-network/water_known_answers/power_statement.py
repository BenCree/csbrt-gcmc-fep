"""What a cohort of N systems can resolve, computed before any water term is.

THE QUESTION. Given N independent systems, could this design tell "the water term
is a constant factor times the measurement" from "the factor is specific to
SiaP"? Three numbers answer it, and all three are properties of the DESIGN, not
of any result, so they are computable now and are the cheapest possible way to
find out that a cohort is too small.

  min_two_sided_p     The smallest two-sided p a PERFECT Spearman correlation can
                      reach with N units, from the exact permutation null: rho = 1
                      occurs for one of the N! orderings, so p = 2/N!. At N = 4
                      that is 0.083, so no cohort of four reaches 0.05 however
                      well the method works. This is a hard floor and not an
                      estimate.
  ci_width_median     Median width of the 95 per cent percentile bootstrap
                      interval on Spearman's rho, simulated at a true rho of 0.8,
                      resampling units with replacement exactly as
                      `claimcheck.relate` does. Spearman spans 2.0 and
                      `claimcheck.relate` calls any interval wider than 1.0
                      uninformative, so the N at which the width crosses 1.0 is
                      the smallest cohort that can return anything but
                      `unverifiable`.
  detectable_ratio    The smallest difference between two systems' calibration
                      factors that N systems could separate at 80 per cent power,
                      given the WITHIN-system spread of the water term measured
                      from the SiaP snapshot. Reported for two spreads, because
                      they differ by more than an order of magnitude and the
                      choice between them is the whole argument.

THE TWO SPREADS, both measured from `data/siap_pairs_wetdry_snapshot.csv`.
  conditions   The four values on the Neu5Ac pair alone, two potentials by two
               protonation routes. This is the optimistic floor: it holds the
               structures fixed and varies only the method.
  preparation  The spread within each ligand pair pooled across the three pairs.
               This is the realistic floor, because a new system arrives with its
               own structures and its own protonation, and that is the variation a
               cross-system comparison is exposed to.

A NOTE ON WHY THIS IS NOT DONE IN LOG UNITS. A calibration factor is
multiplicative, so the natural scale is the logarithm of the ratio. The snapshot
contains water terms of both signs, from -22.77 to +29.36 kcal/mol, and the
logarithm of a negative ratio does not exist. Everything here is therefore in
kcal/mol and in linear ratio units, and the sign instability is reported as its
own number because it is the more important one: a quantity that changes sign
under a preparation choice has no multiplicative calibration to find.

COST. CPU only, a few seconds of simulation, no GPU.
"""
from __future__ import annotations

import argparse
import csv
import math
import random
import statistics
import sys
from itertools import permutations

BOOT_DRAWS = 400
BOOT_REPLICATES = 400
SEED = 20260910


def spearman(xs, ys) -> float | None:
    n = len(xs)
    if n < 3:
        return None

    def rank(v):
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

    rx, ry = rank(list(xs)), rank(list(ys))
    mx, my = sum(rx) / n, sum(ry) / n
    sxx = sum((x - mx) ** 2 for x in rx)
    syy = sum((y - my) ** 2 for y in ry)
    if sxx == 0 or syy == 0:
        return None
    sxy = sum((x - mx) * (y - my) for x, y in zip(rx, ry, strict=True))
    return sxy / math.sqrt(sxx * syy)


def exact_min_p(n: int) -> float:
    """Two-sided p of a perfect ranking under the exact permutation null.

    Enumerated for n <= 8 rather than assumed, because 2/n! is only correct while
    rho = 1 is attained by exactly one permutation, and a reader should be able to
    see that checked.
    """
    if n < 3:
        return 1.0
    if n > 8:
        return 2.0 / math.factorial(n)
    base = list(range(n))
    hits = sum(1 for p in permutations(base) if spearman(base, list(p)) == 1.0)
    return min(1.0, 2.0 * hits / math.factorial(n))


#: A bootstrap interval means nothing if the estimator is undefined on most of
#: the resamples.
MIN_DEFINED_FRACTION = 0.5

#: NOR IF IT IS DEFINED AND TAKES ALMOST NO VALUES. Spearman on n points is a
#: function of a sum of squared rank differences, so it lives on a lattice whose
#: spacing is 12/(n(n^2-1)): at n = 3 that is four possible values and at n = 4
#: eleven. Resampling three units with replacement lands on +1 or -1 almost
#: every time, and the percentile interval of a distribution concentrated on two
#: points comes out with width ZERO. Reported as an interval that would say a
#: three-unit cohort resolves what a twenty-unit cohort struggles with, which is
#: the opposite of the truth. Found by running it: the first version of this
#: table reported width 0.000 at N = 3 and named it the smallest informative
#: cohort.
MIN_DISTINCT_STATISTICS = 10


def ci_width(n: int, rho_true: float, rng: random.Random) -> float:
    """Median 95 per cent bootstrap interval width for Spearman at n units.

    Returns the full range 2.0 where the statistic is undefined on more than half
    the resamples, because a narrow interval built from a handful of degenerate
    replicates is not a narrow interval.
    """
    widths = []
    for _ in range(BOOT_DRAWS // 4):
        xs, ys = [], []
        for _ in range(n):
            a = rng.gauss(0, 1)
            b = rho_true * a + math.sqrt(max(0.0, 1 - rho_true ** 2)) * rng.gauss(0, 1)
            xs.append(a)
            ys.append(b)
        stats = []
        for _ in range(BOOT_REPLICATES):
            idx = [rng.randrange(n) for _ in range(n)]
            r = spearman([xs[i] for i in idx], [ys[i] for i in idx])
            if r is not None:
                stats.append(r)
        if (len(stats) < MIN_DEFINED_FRACTION * BOOT_REPLICATES
                or len(set(stats)) < MIN_DISTINCT_STATISTICS):
            widths.append(2.0)          # degenerate, not precise
            continue
        stats.sort()
        lo = stats[int(0.025 * len(stats))]
        hi = stats[min(len(stats) - 1, int(0.975 * len(stats)))]
        widths.append(hi - lo)
    return statistics.median(widths)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--siap", required=True, help="the water-term snapshot")
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--max-n", type=int, default=20)
    ap.add_argument("--rho-true", type=float, default=0.8,
                    help="the true correlation the interval width is simulated at")
    ap.add_argument("--max-informative-width", type=float, default=1.0,
                    help="claimcheck.relate calls a wider interval uninformative")
    ap.add_argument("--artifact-kcal", type=float, required=True,
                    help="per-structure hydrogen-placement artifact, measured "
                         "elsewhere and passed in rather than assumed here")
    ap.add_argument("--artifact-residue-kcal", type=float, required=True,
                    help="what that artifact leaves in the PAIRED difference, "
                         "which is what the cohort has to resolve against")
    ap.add_argument("--target-factor", type=float, required=True,
                    help="the between-system difference in the calibration factor "
                         "worth detecting, as a fold change; 2.0 asks whether one "
                         "system's factor is half another's")
    ap.add_argument("--seconds-per-configuration", type=float, required=True,
                    help="cost of re-evaluating the hydrogen-dependent part of the "
                         "water term for one sampled orientation set, in GPU seconds")
    ap.add_argument("--structures-per-pair", type=int, default=2)
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()

    lines: list[str] = []

    def say(s: str) -> None:
        print(s, flush=True)
        lines.append(s)

    snap = list(csv.DictReader(open(a.siap)))
    by_lig: dict[str, list[float]] = {}
    measured = {}
    for r in snap:
        by_lig.setdefault(r["ligand"], []).append(float(r["ddg_water"]))
        if (r.get("measured") or "").strip():
            measured[r["ligand"]] = float(r["measured"])

    say("THE WATER TERM AS IT STANDS, from the snapshot")
    for lig, vals in sorted(by_lig.items()):
        say(f"  {lig}: {len(vals)} conditions, {min(vals):+.2f} to {max(vals):+.2f} "
            f"kcal/mol, sd {statistics.stdev(vals):.2f}")
    all_vals = [v for vs in by_lig.values() for v in vs]
    n_pos = sum(1 for v in all_vals if v > 0)
    say(f"  across all {len(all_vals)} conditions: {min(all_vals):+.2f} to "
        f"{max(all_vals):+.2f} kcal/mol, {n_pos} positive and "
        f"{len(all_vals) - n_pos} negative")

    itc_lig = next(iter(measured), None)
    m = measured.get(itc_lig)
    sd_conditions = statistics.stdev(by_lig[itc_lig]) if itc_lig else float("nan")
    # Pooled within-ligand standard deviation: the square root of the mean of the
    # per-ligand variances, which is the spread a new system would inherit.
    sd_preparation = math.sqrt(statistics.mean(
        [statistics.variance(v) for v in by_lig.values() if len(v) > 1]))
    say(f"the only ligand with an ITC number is {itc_lig} at {m} kcal/mol")
    say(f"  within-system sd, conditions only (that ligand): {sd_conditions:.2f} kcal/mol")
    say(f"  within-system sd, pooled across structure pairs: {sd_preparation:.2f} kcal/mol")
    k_hat = statistics.mean(by_lig[itc_lig]) / m
    say(f"  the calibration factor on that one pair: k = {k_hat:.2f}, "
        f"sd(k) = {sd_conditions / m:.2f} from conditions and "
        f"{sd_preparation / m:.2f} from preparation")

    cohort = list(csv.DictReader(open(a.cohort)))
    n_systems = len({r["system"] for r in cohort})
    say(f"the cohort assembled here holds {len(cohort)} pairs over "
        f"{n_systems} independent systems")

    # THE HYDROGEN-PLACEMENT ARTIFACT, measured in `siap_water_ddg` and passed in
    # rather than assumed here. Two per-structure artifacts of this size enter a
    # paired difference with opposite sign and leave a residue; on SiaP +15.58 and
    # +17.15 left -1.57, so the cancellation is 1 - 1.57/16.4 = 90 per cent
    # effective. It is not a law: nothing makes two independently placed hydrogen
    # networks cancel, and the residue is what the cohort has to resolve against.
    cancel = 1.0 - abs(a.artifact_residue_kcal) / max(a.artifact_kcal, 1e-9)
    residue = a.artifact_kcal * (1.0 - cancel)
    say("")
    say(f"the hydrogen-placement artifact is {a.artifact_kcal:.2f} kcal/mol per "
        f"structure and leaves {residue:.2f} kcal/mol in the paired difference, "
        f"a cancellation of {100 * cancel:.0f} per cent")
    say(f"  against a measured effect of {m} kcal/mol that residue is "
        f"{residue / m:.2f} of the whole answer")
    say(f"  the cancellation was observed on ONE pair and is not a law: two "
        f"independently placed networks give a paired error of "
        f"{a.artifact_kcal * math.sqrt(2):.2f} kcal/mol, and everything below "
        f"assumes that worse case")

    # THE TARGET, declared rather than derived. "Is the factor constant or
    # SiaP-specific" is a question about how different two systems' factors may
    # be, so the cohort has to be able to see a difference of that size. A
    # `target_factor` of 2 asks whether one system's k could be half another's.
    target_kcal = k_hat * m * (1.0 - 1.0 / a.target_factor)
    say(f"the difference to be detected: a factor-of-{a.target_factor:g} change in "
        f"k is {target_kcal:.2f} kcal/mol of water term at a measured "
        f"{m} kcal/mol")

    rng = random.Random(SEED)
    rows = []
    for n in range(2, a.max_n + 1):
        p = exact_min_p(n)
        w = ci_width(n, a.rho_true, rng)
        # Two-sample, 80 per cent power, alpha 0.05 two-sided, n/2 systems a side.
        per_arm = max(1, n // 2)
        det_c = 2.802 * (sd_conditions / m) * math.sqrt(2.0 / per_arm)
        det_p = 2.802 * (sd_preparation / m) * math.sqrt(2.0 / per_arm)
        # THE ARTIFACT BUDGET, and the cost of buying it. Both are stated against
        # a target difference the cohort has to see, declared as an argument
        # rather than derived from the noise, because deriving the detectable
        # difference from the noise and then asking what noise is tolerable given
        # that difference is a circle.
        #
        # Two independently placed hydrogen networks entering a paired difference
        # give a paired error of A*sqrt(2). The largest per-structure artifact A
        # this many systems can tolerate follows from requiring that paired error,
        # spread over two arms of n/2 systems, to stay below the target.
        spread = 2.802 * math.sqrt(2.0 / per_arm)
        tolerable = target_kcal / (math.sqrt(2.0) * spread)
        # Averaging M sampled orientations per structure divides the artifact by
        # sqrt(M), so the number of orientations needed is the square of how far
        # the present artifact overshoots. This assumes the orientations are
        # independent draws; a hydrogen-bond NETWORK is correlated, so treat it
        # as a lower bound and read the cost at a larger M beside it.
        frames = max(1.0, (a.artifact_kcal / max(tolerable, 1e-9)) ** 2)
        hours = frames * a.structures_per_pair * a.seconds_per_configuration / 3600.0
        rows.append({
            "n_systems": n,
            "min_two_sided_p": round(p, 6),
            "ci_width_median": round(w, 3),
            "interval_informative": int(w <= a.max_informative_width),
            "detectable_ratio_conditions": round(det_c, 3),
            "detectable_ratio_preparation": round(det_p, 3),
            "tolerable_artifact_kcal": round(tolerable, 2),
            "orientations_needed_per_structure": int(math.ceil(frames)),
            "gpu_hours_per_pair": round(hours, 2),
            "gpu_hours_total": round(hours * n, 1),
            "detectable_log_ratio": round(math.log1p(det_c / max(k_hat, 1e-9)), 4),
        })

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    say("")
    say("WHAT N SYSTEMS CAN RESOLVE")
    say("   N   min p   CI width  informative   tolerable   orientations   "
        "GPU-hours")
    say("                                          kcal/mol   per structure   "
        "  in total")
    for r in rows:
        if r["n_systems"] <= 12 or r["n_systems"] % 4 == 0:
            say(f"  {r['n_systems']:>2}  {r['min_two_sided_p']:>6.4f}  "
                f"{r['ci_width_median']:>8.3f}  "
                f"{'yes' if r['interval_informative'] else 'no':>11}  "
                f"{r['tolerable_artifact_kcal']:>10.2f}  "
                f"{r['orientations_needed_per_structure']:>13d}  "
                f"{r['gpu_hours_total']:>10.1f}")

    first_p = next((r["n_systems"] for r in rows if r["min_two_sided_p"] <= 0.05), None)
    # THE FIRST N AT WHICH THE WIDTH STAYS BELOW THE THRESHOLD, not the first at
    # which it dips below one. The width is noisy at small n and a single lucky
    # simulated cohort crossing the line is not a design that resolves anything.
    first_w = None
    for i, r in enumerate(rows):
        if all(x["interval_informative"] for x in rows[i:]):
            first_w = r["n_systems"]
            break
    say("")
    say(f"a perfect ranking first reaches p <= 0.05 at N = {first_p} systems")
    say(f"a bootstrap interval first falls below width "
        f"{a.max_informative_width} at N = {first_w} systems")
    say(f"the cohort has N = {n_systems}, so W4 and W5 return `unverifiable` "
        f"whatever the water term says")
    biggest = max(r["tolerable_artifact_kcal"] for r in rows)
    say(f"the largest per-structure artifact any cohort up to N = {a.max_n} could "
        f"tolerate is {biggest:.2f} kcal/mol, against the {a.artifact_kcal:.2f} "
        f"kcal/mol present")
    if biggest < a.artifact_kcal:
        say("SO NO COHORT OF ANY SIZE ANSWERS THE QUESTION on structures whose "
            "water hydrogens are placed once. Adding systems does not help: the "
            "artifact enters every one of them and does not average away across "
            "systems, only across orientations within a structure.")
    at5 = next((r for r in rows if r["n_systems"] == 5), rows[-1])
    say("")
    say("THE COSTED ROUTE OUT, since a cohort of zero with a price is more useful "
        "than a cohort of zero")
    say(f"  at N = {at5['n_systems']} systems the tolerable artifact is "
        f"{at5['tolerable_artifact_kcal']:.2f} kcal/mol, so averaging "
        f"{at5['orientations_needed_per_structure']} sampled hydrogen orientations "
        f"per structure brings {a.artifact_kcal:.2f} kcal/mol below it")
    say(f"  that is {at5['gpu_hours_per_pair']:.2f} GPU-hours per pair at "
        f"{a.seconds_per_configuration:g} s per orientation set, "
        f"{at5['gpu_hours_total']:.1f} GPU-hours for the whole cohort")
    say("  THE ASSUMPTION THAT COULD BE WRONG: the orientations are treated as "
        "independent draws, and a hydrogen-bond network is correlated, so this is "
        "a lower bound. At 100 orientations per structure the cost is "
        f"{100 * a.structures_per_pair * a.seconds_per_configuration / 3600:.2f} "
        "GPU-hours per pair, which is still small.")
    say("  THE CHEAPNESS IS THE POINT. Sampling hydrogens on the pairs that "
        "already exist costs GPU-hours; finding more known-answer pairs requires "
        "experiments that have not been done.")
    with open(a.report, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
