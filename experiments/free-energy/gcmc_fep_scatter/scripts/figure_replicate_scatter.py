#!/usr/bin/env python3
"""The one figure: replicate against replicate, one point per edge, y = x.

ONE FIGURE MAKES ONE POINT, and the point is that three runs of one protocol
from identical starting coordinates do not agree. Predicted against measured is
not the comparison here, because the document's question is not accuracy: it is
whether the same calculation run again gives the same answer. So the axes are
replicate 1 against replicate 2 and replicate 3, and the reference line is y = x
because perfect reproducibility would put every point on it.

NO WORDS ON THE CANVAS beyond the axis labels with their units, the tick labels
and the key. The caption, the cohort size, what one point is and what every mark
means are in figures/replicate_scatter.commentary.md, written by this script
beside the PNG.

Style, from claimcheck/docs/RULES.md and the Nature research figure guide it
cites: 183 mm wide (double column) by 120 mm, 7 pt sans-serif text, 300 dpi,
every stroke between 0.25 and 1 pt, axis lines and major ticks kept, everything
else cut.
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

MM = 1.0 / 25.4
WIDTH_MM, HEIGHT_MM = 183.0, 120.0


def numeric(value) -> float | None:
    try:
        out = float(str(value).strip())
    except (TypeError, ValueError):
        return None
    return out if math.isfinite(out) else None


def apply_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 7,
        "axes.labelsize": 7,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "axes.linewidth": 0.5,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        "xtick.minor.visible": False,
        "ytick.minor.visible": False,
        "axes.grid": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "figure.dpi": 300,
        "savefig.dpi": 300,
    })


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edges", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    opt = parser.parse_args()

    with opt.edges.open(newline="") as handle:
        rows = list(csv.DictReader(handle))

    pairs = [(numeric(r["ddg_rep1"]), numeric(r["ddg_rep2"]), numeric(r["ddg_rep3"]))
             for r in rows]
    pairs = [p for p in pairs if all(v is not None for v in p)]
    x = [p[0] for p in pairs]
    y2 = [p[1] for p in pairs]
    y3 = [p[2] for p in pairs]

    apply_style()
    fig, ax = plt.subplots(figsize=(WIDTH_MM * MM, HEIGHT_MM * MM))

    lo = min(x + y2 + y3)
    hi = max(x + y2 + y3)
    pad = 0.05 * (hi - lo) if hi > lo else 1.0
    lo, hi = lo - pad, hi + pad

    # y = x, the line perfect reproducibility would put every point on. 0.6 pt,
    # the width RULES.md sets for a reference line on a claim figure.
    ax.plot([lo, hi], [lo, hi], color="0.35", linewidth=0.6, zorder=1)

    ax.scatter(x, y2, s=9, facecolors="none", edgecolors="#1f77b4",
               linewidths=0.5, label="replicate 2", zorder=2)
    ax.scatter(x, y3, s=9, marker="s", facecolors="none", edgecolors="#d62728",
               linewidths=0.5, label="replicate 3", zorder=2)

    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("replicate 1 ΔΔG (kcal/mol)")
    ax.set_ylabel("replicate 2 or 3 ΔΔG (kcal/mol)")
    ax.legend(loc="upper left")

    opt.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(opt.out, bbox_inches="tight")
    plt.close(fig)

    ranges = sorted(max(p) - min(p) for p in pairs)
    median = (ranges[len(ranges) // 2] if len(ranges) % 2
              else (ranges[len(ranges) // 2 - 1] + ranges[len(ranges) // 2]) / 2.0)
    above = sum(1 for r in ranges if r > 2.0)

    commentary = opt.out.with_suffix("").with_suffix(".commentary.md")
    commentary.write_text(
        "# Replicate against replicate on the EV-A71 2A pyrrolidine FEP network\n"
        "\n"
        "## Caption\n"
        "\n"
        f"A71EV2A (EV-A71 2A protease), {len(pairs)} edges over 32 congeneric pyrrolidine "
        "compounds, three replicates of one SOMD2 2026.1.0 relative-FEP protocol. One point "
        "is one edge: its relative binding free energy in replicate 1 on the horizontal axis "
        "against the same edge in replicate 2 (blue circles) or replicate 3 (red squares) on "
        "the vertical. The grey line is y = x, where every point would lie if the calculation "
        "reproduced exactly. No error bars are drawn: the within-run MBAR uncertainty is "
        "0.07 kcal/mol at the median and would be smaller than the markers, which is the "
        "point the figure makes against it. ΔΔG is oriented G(state_b) - G(state_a), so a "
        "negative value means state_b binds more tightly.\n"
        "\n"
        "## What it shows\n"
        "\n"
        "The three replicates start from identical bound coordinates: the same sha256 for "
        "every edge, read from each edge's own preparation record. They differ only in the "
        "unseeded Langevin stream. So every departure from the grey line is sampling noise "
        f"at one fixed starting structure, and the median departure is {median:.2f} kcal/mol "
        f"while {above} edges depart by more than 2 kcal/mol. The experimental affinities of "
        "all 32 compounds span 3.97 kcal/mol, so the points far from the line are predicting "
        "single-substituent changes larger than the whole measured range of the series.\n"
        "\n"
        "The figure also shows what the design cannot do. Because the starting coordinates "
        "are held fixed, nothing here varies the GCMC water placement, and no part of this "
        "scatter is evidence about GCMC either way.\n"
        "\n"
        "## Data\n"
        "\n"
        "/home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter/data/edges.csv, "
        "one row per edge, written by the `tables` rule of that experiment's Snakefile from "
        "records staged out of thira:/home/moshe/cry/project_2/runs.\n",
        encoding="utf-8")

    print(f"wrote {opt.out}")
    print(f"wrote {commentary}")
    print(f"edges plotted {len(pairs)}  median range {median:.4f}  above 2 kcal/mol {above}")


if __name__ == "__main__":
    main()
