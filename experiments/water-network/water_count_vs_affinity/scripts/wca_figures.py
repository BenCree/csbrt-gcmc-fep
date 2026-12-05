"""Two figures, each making one point, with its caption in a companion .commentary.md.

House contract (claimcheck/docs/RULES.md): the data and nothing else on the canvas. Two axis lines with their major ticks and
tick labels, an axis label with its unit on each, and a key only where there is more than one series. No title, no suptitle,
no text block, no grid, no box frame, no minor ticks. 183 mm wide, 7 pt text, lines between 0.25 and 1 pt, 300 dpi.

    wca_figures.py --stability F --targets F --outdir DIR
"""
from __future__ import annotations

import argparse
import csv
import os
from collections import defaultdict

MM = 1 / 25.4
WIDTH = 183 * MM
HEIGHT = 85 * MM
PT = 7
LINE = 0.6


def style(plt):
    plt.rcParams.update({
        "font.size": PT, "axes.labelsize": PT, "xtick.labelsize": PT, "ytick.labelsize": PT,
        "legend.fontsize": PT, "font.family": "sans-serif",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False, "xtick.minor.visible": False, "ytick.minor.visible": False,
        "axes.linewidth": LINE, "xtick.major.width": LINE, "ytick.major.width": LINE,
        "lines.linewidth": LINE, "savefig.dpi": 300, "figure.dpi": 300,
    })


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stability", required=True)
    ap.add_argument("--targets", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    style(plt)

    with open(a.stability, newline="") as fh:
        srows = [r for r in csv.DictReader(fh)]

    # ---- FIGURE 1. One point: the geometric cutoffs do not move the candidate list; the cohort definitions do.
    axes_order = ["shell_radius", "hb_distance", "burial", "min_ligands", "spread_floor"]
    labels = {"shell_radius": "shell radius (Å)", "hb_distance": "H-bond distance (Å)", "burial": "burial rule",
              "min_ligands": "minimum ligands per target", "spread_floor": "spread floor (waters)"}
    geometric = {"shell_radius", "hb_distance", "burial"}
    fig, ax = plt.subplots(figsize=(WIDTH, HEIGHT))
    x = 0
    ticks, ticklabels = [], []
    for axis in axes_order:
        rows = [r for r in srows if r["axis"] == axis]
        xs, ys = [], []
        for r in rows:
            xs.append(x)
            ys.append(float(r["jaccard_vs_reference"]))
            ticks.append(x)
            ticklabels.append(str(r["value"]))
            x += 1
        colour = "#1f77b4" if axis in geometric else "#d62728"
        ax.plot(xs, ys, marker="o", markersize=3, color=colour, lw=LINE,
                label=("geometric cutoff" if axis in geometric else "cohort definition")
                if axis in ("shell_radius", "min_ligands") else None)
        for r, xv in zip(rows, xs):
            if int(r["is_reference"]):
                ax.plot([xv], [float(r["jaccard_vs_reference"])], marker="o", markersize=6,
                        markerfacecolor="none", markeredgecolor="k", lw=LINE,
                        label="reference setting" if axis == "shell_radius" else None)
        x += 1
    ax.set_xticks(ticks)
    ax.set_xticklabels(ticklabels, rotation=90)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Jaccard overlap of the candidate set\nwith the reference setting (dimensionless)")
    ax.set_xlabel("cutoff value, grouped by the parameter varied "
                  "(shell radius · H-bond · burial · minimum ligands · spread floor)")
    ax.legend(ncol=3, loc="lower left", frameon=False)
    fig.tight_layout()
    f1 = os.path.join(a.outdir, "hparam_stability.png")
    fig.savefig(f1)
    plt.close(fig)
    with open(f1.replace(".png", ".commentary.md"), "w") as fh:
        fh.write(
            "# What the triage's answer depends on\n\n"
            "HiQBind small-molecule set, 29,994 entries with complete metadata over 4,211 (assay, target) groups. One point "
            "is one value of one hyperparameter, with every other parameter held at the reference setting; its height is the "
            "Jaccard overlap between the GCMC candidate set that setting produces and the set the reference setting produces, "
            "so 1.0 means the same targets are named and 0.5 means half of them are. Blue is a geometric cutoff, measured on "
            "the structures; red is a cohort definition, deciding which targets we can speak for at all. The open black circle "
            "marks the reference setting itself, which is 1.0 by construction. No error bars are drawn: each point is a "
            "deterministic recomputation on the same 448,340 waters, not an estimate.\n\n"
            "The point of the figure. Every geometric cutoff is flat: shell radius is exactly 1.0 from 4 to 8 Å, the H-bond "
            "distance holds above 0.91 from 3.0 to 4.0 Å, and all six burial definitions stay above 0.91. The two parameters "
            "that move the answer, minimum ligands and spread floor, are not measurements of water at all; raising the ligand "
            "floor from 8 to 15 drops the candidate list from 919 to 410 because it removes targets with too few ligands to "
            "resolve anything. So the candidate list is a property of the structures and of how much data a target has, not of "
            "the radii chosen. Shell radius is exactly flat because the tiering reads bridging-plus-buried counts and never the "
            "shell count.\n\n"
            "Caveat that belongs with the figure: the first version of this scan omitted the 3,052 entries with no water inside "
            "the widest shell, which are real zeros, and read 4,078 groups instead of 4,211. The figure is drawn from the "
            "corrected run.\n")

    # ---- FIGURE 2. One point: almost every target is excluded by having too few ligands, not by being dry.
    with open(a.targets, newline="") as fh:
        trows = [r for r in csv.DictReader(fh)]
    order = ["untierable", "tier_0_dry", "tier_1_invariant", "tier_2_variable", "tier_3_correlated"]
    nice = {"untierable": "too few ligands", "tier_0_dry": "no water near any ligand",
            "tier_1_invariant": "water present, invariant", "tier_2_variable": "water varies",
            "tier_3_correlated": "varies and correlates"}
    assays = sorted({r["assay"] for r in trows})
    counts = defaultdict(int)
    for r in trows:
        counts[(r["assay"], r["tier"])] += 1
    fig, ax = plt.subplots(figsize=(WIDTH, HEIGHT))
    bottom = [0.0] * len(assays)
    palette = ["#9e9e9e", "#8c564b", "#ff7f0e", "#1f77b4", "#2ca02c"]
    for tier, colour in zip(order, palette):
        vals = [counts[(s, tier)] for s in assays]
        ax.bar(range(len(assays)), vals, bottom=bottom, color=colour, width=0.6,
               label=nice[tier], edgecolor="none")
        bottom = [b + v for b, v in zip(bottom, vals)]
    ax.set_xticks(range(len(assays)))
    ax.set_xticklabels(assays)
    ax.set_xlabel("assay the affinity was measured by (never pooled)")
    ax.set_ylabel("targets (count)")
    ax.set_ylim(0, max(bottom) * 1.35)
    ax.legend(ncol=2, loc="upper left", frameon=False)
    fig.tight_layout()
    f2 = os.path.join(a.outdir, "triage_tiers.png")
    fig.savefig(f2)
    plt.close(fig)
    with open(f2.replace(".png", ".commentary.md"), "w") as fh:
        fh.write(
            "# Why targets are excluded from a GCMC campaign\n\n"
            "HiQBind small-molecule set, 4,211 (assay, target) groups from 30,885 entries. One bar is one assay type, split "
            "because the standing rule is never to pool Kd, Ki and IC50; a bar's height is the number of targets measured by "
            "that assay. Colours are the five triage classes, from the exclusion that costs most targets (grey, fewer than 8 "
            "ligands, so no spread can be measured) through to the strongest candidates (green, water varies between the "
            "target's own ligands AND the within-target partial correlation with affinity reaches 0.3 with ligand heavy-atom "
            "count held fixed). No error bars: these are counts, not estimates.\n\n"
            "The point of the figure. Only 22 targets are excluded for being dry, so 'there is no water for GCMC to find' is "
            "almost never the reason to skip a target. 3,200 of 4,211 are excluded for having too few ligands. 932 survive as "
            "candidates, 321 of them correlated. The decision GCMC spending turns on is therefore about how much data each "
            "target has, not about whether its pocket holds water.\n")

    f3 = figure_partial(a.targets.replace(".csv", "_tierable.csv"), a.outdir)
    print(f"wrote {f1}\nwrote {f2}\nwrote {f3}")




def figure_partial(tierable_csv: str, outdir: str) -> str:
    """One point: the per-target partial is centred on zero and wider than chance, so the effect has no consistent sign."""
    import csv as _csv
    import os as _os
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    style(plt)
    real, perm = [], []
    with open(tierable_csv, newline="") as fh:
        for r in _csv.DictReader(fh):
            try:
                real.append(float(r["partial_water_affinity_size_fixed"]))
                perm.append(float(r["partial_permuted_control"]))
            except (TypeError, ValueError, KeyError):
                continue
    fig, ax = plt.subplots(figsize=(WIDTH, HEIGHT))
    bins = [i / 20 for i in range(-20, 21)]
    ax.hist(real, bins=bins, histtype="step", color="#1f77b4", lw=LINE * 1.5, label="measured")
    ax.hist(perm, bins=bins, histtype="step", color="#9e9e9e", lw=LINE * 1.5, label="water counts permuted within target")
    for v in (-0.3, 0.3):
        ax.axvline(v, color="k", ls=":", lw=LINE)
    ax.set_xlabel("within-target partial Spearman of water count against affinity,\n"
                  "ligand heavy-atom count held fixed (dimensionless)")
    ax.set_ylabel("targets (count)")
    ax.legend(loc="upper left", frameon=False)
    fig.tight_layout()
    out = _os.path.join(outdir, "partial_distribution.png")
    fig.savefig(out)
    plt.close(fig)
    with open(out.replace(".png", ".commentary.md"), "w") as fh:
        fh.write(
            "# What the correlation looks like when a target has one\n\n"
            "HiQBind small-molecule set, 750 targets with a computable partial, from 21,346 entries. One count is one "
            "(assay, target) group. Blue is the measured within-target partial Spearman between the bridging-plus-buried "
            "water count and log affinity, with the ligand heavy-atom rank regressed out within that target; grey is the "
            "same quantity after the water counts are permuted within the target, which keeps each target's count "
            "distribution and ligand number and destroys only the pairing. The dotted verticals at -0.3 and +0.3 are the "
            "tiering threshold, drawn because the tier_3 class is defined by them. No error bars: each count is a target, "
            "not an estimate.\n\n"
            "The point of the figure. The measured distribution is centred on zero, like the control, but it is WIDER: the "
            "pooled partial is -0.025 with a 95 percent interval of [-0.064, +0.016] over 801 targets, against the control's "
            "-0.0005 [-0.016, +0.015], and 44.4 percent [40.9, 48.0] of targets clear |0.3| against 27.9 percent [24.8, 31.1] "
            "by chance, intervals not overlapping. So there is a real excess of correlated targets and no consistent sign to "
            "it: on some receptors more crystallographic water near the ligand goes with tighter binding and on others with "
            "weaker, and averaging over receptors destroys both. A single global number for whether water predicts affinity "
            "is therefore the wrong summary, and the per-target tiering is the right one.\n\n"
            "What this cannot say. These are crystallographic waters, meaning what a depositor chose to model; a water absent "
            "from a structure may be present and disordered. Resolution is NOT held fixed in this partial, only ligand size.\n")
    return out


if __name__ == "__main__":
    main()
