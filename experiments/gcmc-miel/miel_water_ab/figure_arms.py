"""Every arm against the label, and every arm's interval against the control.

WHAT ONE POINT IS. In the scatter panels, one compound: its arm value on x and
its experimental pK_D on y. In the summary panel, one arm: its Spearman rho
against pK_D with the bootstrap interval that resamples the declared unit.

WHY BOTH PANELS. A correlation coefficient hides its own shape. This project
has been caught three times by a number that looked like a relationship and was
a wedge, a size proxy or a tie structure, so the points travel beside the
coefficient rather than underneath it.

WHAT THE SHADED BAND IS. The random control's own interval, drawn across every
arm. An arm inside it has not been distinguished from noise by this design, and
saying so is the point of carrying the control. The band is a property of the
cohort and the resampling unit, not of any arm.

SIGN. A more negative interaction energy should mean tighter binding, so a
useful energy arm gives a NEGATIVE rho against pK_D while heavy-atom count gives
a positive one. The two therefore point opposite ways by construction and the
summary panel plots rho as signed rather than absolute, so that is visible.

This script takes its inputs. It knows nothing about which cohort it is drawing
beyond what the tables and `--dataset` tell it.
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(path):
    with open(path) as handle:
        return list(csv.DictReader(handle))


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--joined", required=True,
                        help="one row per compound, one column per arm")
    parser.add_argument("--arms", required=True,
                        help="one row per arm: rho, ci_low, ci_high, n")
    parser.add_argument("--label", default="pkd", help="the column on y")
    parser.add_argument("--label-name", default="experimental pK$_D$")
    parser.add_argument("--unit-column", default="butina_cluster",
                        help="the resampling unit, named on the figure")
    parser.add_argument("--dataset", required=True,
                        help="the cohort's name, written on the figure")
    parser.add_argument("--control", default="random_control")
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()

    rows = read(args.joined)
    arms = read(args.arms)
    if not rows or not arms:
        print("FAIL: an input table is empty")
        return 1

    label = np.array([number(r[args.label]) for r in rows])
    units = {r.get(args.unit_column, "") for r in rows}
    names = [a["arm"] for a in arms]
    stats = {a["arm"]: a for a in arms}

    control = stats.get(args.control)
    band = ((number(control["ci_low"]), number(control["ci_high"]))
            if control else None)

    columns = len(names) + 1
    width = min(4, columns)
    height = int(np.ceil(columns / width))
    figure, axes = plt.subplots(height, width, figsize=(3.4 * width, 3.3 * height))
    axes = np.atleast_1d(axes).ravel()

    lines = [f"{args.dataset}: {len(rows)} rows, {len(units)} {args.unit_column} values",
             f"resampling unit: {args.unit_column}", ""]

    for axis, name in zip(axes, names):
        values = np.array([number(r.get(name, "")) for r in rows])
        keep = np.isfinite(values) & np.isfinite(label)
        rho, lo, hi = (number(stats[name]["rho"]), number(stats[name]["ci_low"]),
                       number(stats[name]["ci_high"]))
        axis.scatter(values[keep], label[keep], s=12, alpha=0.55,
                     edgecolor="none", color="#3b6ea5")
        axis.set_title(f"{name}\n"
                       fr"$\rho$ = {rho:+.3f} [{lo:+.3f}, {hi:+.3f}], n = {keep.sum()}",
                       fontsize=8)
        axis.set_xlabel(name, fontsize=7)
        axis.set_ylabel(args.label_name, fontsize=7)
        axis.tick_params(labelsize=6)
        if keep.sum() < len(rows):
            axis.text(0.02, 0.02, f"{len(rows) - int(keep.sum())} not finite",
                      transform=axis.transAxes, fontsize=6, color="#a33")
        lines.append(f"  {name:<24}{rho:>+8.3f}  [{lo:>+6.3f}, {hi:>+6.3f}]"
                     f"{int(keep.sum()):>6}")

    summary = axes[len(names)]
    order = np.arange(len(names))
    rhos = np.array([number(stats[n]["rho"]) for n in names])
    los = np.array([number(stats[n]["ci_low"]) for n in names])
    his = np.array([number(stats[n]["ci_high"]) for n in names])
    finite = np.isfinite(rhos)
    if band is not None:
        summary.axhspan(band[0], band[1], color="#bbb", alpha=0.35, zorder=0,
                        label=f"{args.control} interval")
    summary.axhline(0.0, color="#444", linewidth=0.8, zorder=1)
    summary.errorbar(order[finite], rhos[finite],
                     yerr=[rhos[finite] - los[finite], his[finite] - rhos[finite]],
                     fmt="o", markersize=4, capsize=3, color="#3b6ea5", zorder=2)
    summary.set_xticks(order)
    summary.set_xticklabels(names, rotation=90, fontsize=6)
    summary.set_ylabel(fr"Spearman $\rho$ against {args.label_name}", fontsize=7)
    summary.set_title(f"every arm, interval resampling {args.unit_column}",
                      fontsize=8)
    summary.tick_params(labelsize=6)
    summary.legend(fontsize=6, loc="best")

    for axis in axes[len(names) + 1:]:
        axis.axis("off")

    figure.suptitle(f"{args.dataset}, {len(rows)} compounds, "
                    f"{len(units)} {args.unit_column} values; "
                    f"interval resamples {args.unit_column}", fontsize=10)
    figure.tight_layout(rect=(0, 0, 1, 0.96))
    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out)

    if band is not None:
        inside = [n for n in names
                  if np.isfinite(number(stats[n]["rho"]))
                  and band[0] <= number(stats[n]["rho"]) <= band[1]]
        lines.append("")
        lines.append(f"arms inside the {args.control} interval "
                     f"[{band[0]:+.3f}, {band[1]:+.3f}], so not distinguished "
                     f"from noise by this design: "
                     f"{', '.join(inside) if inside else 'none'}")
    report = pathlib.Path(args.report)
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
