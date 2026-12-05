"""Does putting waters in the pocket change the ranking, and which waters.

THREE NUMBERS PER ARM, AND THE THIRD IS THE ONE THAT DECIDES.

  Spearman against pKD, with a bootstrap interval resampled over BUTINA
  CLUSTERS and not over compounds. Compounds in one cluster are near-duplicates
  of each other, so resampling them would report an interval narrower than the
  data supports.

  The PAIRED difference against the dry arm, resampled over the same clusters.
  The arms share every compound, every pose and every pocket, so the paired
  difference is what the design measures and two separate intervals would
  measure the width of the cohort instead. This repository has already made
  that mistake once on a seed sweep, where unpaired error bars looked
  inconclusive on data that supported a conclusion.

  The PARTIAL Spearman holding heavy-atom count fixed, computed as the
  correlation of within-cohort rank residuals. Heavy-atom count out-predicts
  every interaction energy this project has tested out of fold, so an arm that
  only ranks because bigger fragments bind harder has not earned anything. A
  partial near zero with a healthy raw correlation is a size proxy, which is
  exactly what a desolvation term turned out to be at +0.422 raw and +0.011 out
  of fold.

WHAT A VERDICT MEANS HERE. An interval containing zero is UNRESOLVED, not
absent. An arm whose paired difference is entirely below zero has made the
ranking WORSE, which is a result and is what the bulk desolvation term did at
-0.15 [-0.38, -0.03] in fep_value exp7.

THE SIGN CONVENTION, STATED ONCE. A more negative interaction energy should mean
tighter binding, so the raw Spearman against pKD is expected NEGATIVE. To make
the table readable, the ranking quality reported is the correlation against pKD
with its sign flipped, so larger is better for every arm including heavy-atom
count. The unflipped value is in the table under `spearman_raw`.
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np


def rank(values):
    from scipy.stats import rankdata
    return rankdata(values)


def spearman(x, y):
    from scipy.stats import spearmanr
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return float("nan")
    return float(spearmanr(x, y).statistic)


def partial_spearman(x, y, control):
    """Spearman between x and y with `control` held fixed, via rank residuals."""
    if len(x) < 4:
        return float("nan")
    rx, ry, rc = rank(x), rank(y), rank(control)
    design = np.column_stack([np.ones_like(rc), rc])
    bx = np.linalg.lstsq(design, rx, rcond=None)[0]
    by = np.linalg.lstsq(design, ry, rcond=None)[0]
    return spearman(rx - design @ bx, ry - design @ by)


def cluster_bootstrap(frame, statistic, n, rng):
    """Resample whole Butina clusters, not compounds."""
    clusters = frame.butina_cluster.to_numpy()
    unique = np.unique(clusters)
    index = {c: np.flatnonzero(clusters == c) for c in unique}
    draws = []
    for _ in range(n):
        picked = rng.choice(unique, size=unique.size, replace=True)
        rows = np.concatenate([index[c] for c in picked])
        value = statistic(frame.iloc[rows])
        if np.isfinite(value):
            draws.append(value)
    if len(draws) < 20:
        return float("nan"), float("nan")
    return float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5))


def main() -> int:
    import pandas as pd

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scored", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20260919)
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)
    frame = pd.read_csv(args.scored)
    arms = [c[len("e_int_"):] for c in frame.columns if c.startswith("e_int_")]

    rows, lines, paired = [], [], []
    lines.append(f"{len(frame)} compounds over {frame.butina_cluster.nunique()} "
                 f"Butina clusters, one A71EV2A receptor family")
    lines.append("")
    lines.append("RANKING, sign flipped so larger is better. Interval resampled "
                 "over Butina clusters.")

    def add(name, column, flip):
        sign = -1.0 if flip else 1.0

        def raw(f):
            return sign * spearman(f[column], f.pkd)

        def partial(f):
            return sign * partial_spearman(f[column], f.pkd, f.n_heavy)

        value = raw(frame)
        lo, hi = cluster_bootstrap(frame, raw, args.bootstrap, rng)
        pvalue = partial(frame)
        plo, phi = cluster_bootstrap(frame, partial, args.bootstrap, rng)
        rows.append({"arm": name, "column": column, "n": len(frame),
                     "spearman": value, "ci_lo": lo, "ci_hi": hi,
                     "spearman_raw": sign * value,
                     "partial_given_n_heavy": pvalue,
                     "partial_lo": plo, "partial_hi": phi})
        lines.append(f"  {name:22s} rho {value:+.3f} [{lo:+.3f}, {hi:+.3f}]"
                     f"   partial given heavy atoms {pvalue:+.3f} "
                     f"[{plo:+.3f}, {phi:+.3f}]")

    for arm in arms:
        add(f"e_int_{arm}", f"e_int_{arm}", flip=True)
    add("heavy_atom_count", "n_heavy", flip=False)
    if "random_score" in frame:
        add("random_control", "random_score", flip=False)

    # ---- the primary question: distance from the deposited-water answer ----
    if "e_int_crystal" in frame:
        others = [a for a in arms if a != "crystal"]
        lines.append("")
        lines.append("ACCURACY AGAINST THE DEPOSITED WATERS, the primary "
                     "question. Median |arm - crystal| in kcal/mol, resampled "
                     "over Butina clusters. Lower is better; the scorer's own "
                     "error is common to every arm and cancels.")
        for arm in others:
            def err(f, arm=arm):
                return float(np.median(np.abs(f[f"e_int_{arm}"] - f.e_int_crystal)))

            def signed(f, arm=arm):
                return float(np.median(f[f"e_int_{arm}"] - f.e_int_crystal))

            value = err(frame)
            lo, hi = cluster_bootstrap(frame, err, args.bootstrap, rng)
            bias = signed(frame)
            rows.append({"arm": f"abs_err_{arm}", "column": f"e_int_{arm}",
                         "n": len(frame), "median_abs_err": value,
                         "abs_err_lo": lo, "abs_err_hi": hi,
                         "median_signed_err": bias})
            lines.append(f"  {arm:10s} {value:6.2f} [{lo:.2f}, {hi:.2f}] "
                         f"kcal/mol   signed {bias:+6.2f}")

        lines.append("")
        lines.append("PAIRED, each arm against the dry null on the same "
                     "compounds. Negative means that arm is CLOSER to the "
                     "deposited-water answer than ignoring water is, which is "
                     "the result the method arm needs.")
        for arm in others:
            if arm == "dry":
                continue

            def gain(f, arm=arm):
                a = np.abs(f[f"e_int_{arm}"] - f.e_int_crystal)
                d = np.abs(f.e_int_dry - f.e_int_crystal)
                return float(np.median(a - d))

            value = gain(frame)
            lo, hi = cluster_bootstrap(frame, gain, args.bootstrap, rng)
            verdict = ("CLOSER" if hi < 0 else "FURTHER" if lo > 0 else "unresolved")
            paired.append({"arm": arm, "reference": "dry_abs_err",
                           "delta_abs_err": value, "delta_lo": lo,
                           "delta_hi": hi, "verdict": verdict})
            lines.append(f"  {arm:10s} {value:+.3f} [{lo:+.3f}, {hi:+.3f}] "
                         f"kcal/mol  {verdict}")

        # A method arm that only matches `random` has not placed water, it has
        # placed oxygen. This is the contrast that decides what gcmc means.
        if "gcmc" in others and "random" in others:
            def against_random(f):
                g = np.abs(f.e_int_gcmc - f.e_int_crystal)
                r = np.abs(f.e_int_random - f.e_int_crystal)
                return float(np.median(g - r))

            value = against_random(frame)
            lo, hi = cluster_bootstrap(frame, against_random, args.bootstrap, rng)
            verdict = ("CLOSER" if hi < 0 else "FURTHER" if lo > 0 else "unresolved")
            paired.append({"arm": "gcmc", "reference": "random_abs_err",
                           "delta_abs_err": value, "delta_lo": lo,
                           "delta_hi": hi, "verdict": verdict})
            lines.append(f"  gcmc against RANDOM waters, not against dry: "
                         f"{value:+.3f} [{lo:+.3f}, {hi:+.3f}] kcal/mol  "
                         f"{verdict}")

    lines.append("")
    lines.append("RANKING, secondary. PAIRED against the dry arm, over the same compounds, same "
                 "poses, same pockets. Negative means the waters made the "
                 "ranking worse.")
    for arm in arms:
        if arm == "dry":
            continue

        def difference(f, arm=arm):
            return (-spearman(f[f"e_int_{arm}"], f.pkd)) - (-spearman(f.e_int_dry, f.pkd))

        value = difference(frame)
        lo, hi = cluster_bootstrap(frame, difference, args.bootstrap, rng)
        verdict = ("BETTER" if lo > 0 else "WORSE" if hi < 0 else "unresolved")
        paired.append({"arm": arm, "reference": "dry", "delta_spearman": value,
                       "delta_lo": lo, "delta_hi": hi, "verdict": verdict})
        lines.append(f"  {arm:10s} {value:+.4f} [{lo:+.4f}, {hi:+.4f}]  {verdict}")

    # How much the waters moved the energy at all, which bounds every ranking
    # difference above: arms that agree at rho 0.99 cannot rank very differently.
    lines.append("")
    lines.append("AGREEMENT between each water arm's energy and the dry arm's:")
    for arm in arms:
        if arm == "dry":
            continue
        agreement = spearman(frame[f"e_int_{arm}"], frame.e_int_dry)
        shift = float(np.median(frame[f"e_int_{arm}"] - frame.e_int_dry))
        lines.append(f"  {arm:10s} rho {agreement:+.3f}, median shift "
                     f"{shift:+.2f} kcal/mol")

    table = pd.concat([pd.DataFrame(rows), pd.DataFrame(paired)], ignore_index=True)
    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out, index=False)

    report = pathlib.Path(args.report)
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
