"""Does a single-frame energy find the waters the trajectory says are trapped?

Panel A: interaction energy against how many distinct molecules visit the site.
The two structural sites sit alone at the bottom left, one water each and the
strongest energies; the bulk sites cluster at the top right.
Panel B: energy against residence, the quantity it tracks best.
Panel C: the same energy against occupancy, which is what every hydration-site
method reports and which separates the populations less well. The two panels
share an axis so the difference is read directly.
"""
from __future__ import annotations
import argparse, csv, math, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def spearman(x, y):
    """scipy, because TIES MATTER HERE and an argsort ranking mishandles them.

    21 of 28 sites share a median residence of exactly 1.0 frame. Ranking by
    argsort gives those tied values arbitrary distinct ranks, which randomises
    them against each other and collapses the correlation from -0.613 to -0.031.
    Average ranks over ties is the definition of Spearman and is what scipy does.
    """
    from scipy import stats
    return float(stats.spearmanr(np.asarray(x, float), np.asarray(y, float)).statistic)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--joined", required=True)
    ap.add_argument("--png", required=True); ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    R = [r for r in csv.DictReader(open(a.joined)) if r["mean_e_int_kcal"] != ""]
    E = np.array([float(r["mean_e_int_kcal"]) for r in R])
    N = np.array([float(r["n_distinct_waters"]) for r in R])
    T = np.array([float(r["median_residence_frames"]) for r in R])
    O = np.array([float(r["mean_occupancy"]) for r in R])
    S = np.array([int(r["structural"]) for r in R], bool)
    ids = [r["site_id"] for r in R]
    say(f"{len(R)} sites with an energy; {int(S.sum())} structural")

    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2))
    def panel(ax, y, ylab, title, logy=False):
        ax.scatter(E[~S], y[~S], s=42, color="#4a7fb5", edgecolors="k", linewidths=0.4,
                   label=f"bulk, >5 distinct waters (n={int((~S).sum())})")
        ax.scatter(E[S], y[S], s=170, marker="*", color="#c0504d", edgecolors="k",
                   linewidths=0.6, label=f"structural, <5 (n={int(S.sum())})")
        for i in np.flatnonzero(S):
            ax.annotate(ids[i], (E[i], y[i]), fontsize=9, xytext=(6, 4),
                        textcoords="offset points")
        if logy:
            ax.set_yscale("log")
        ax.set_xlabel("per-water $E_{int}$ / kcal mol$^{-1}$ (single frames)")
        ax.set_ylabel(ylab)
        ax.set_title(f"{title}\n$\\rho$ = {spearman(E, y):+.3f}")
        ax.legend(fontsize=8, loc="best")

    panel(axes[0], N, "distinct water molecules visiting (log)",
          "A. one water, or several hundred?", logy=True)
    nties = int((T == np.median(T)).sum())
    panel(axes[1], T, "median residence / frames (log)",
          f"B. energy tracks residence\n({nties} of {len(T)} sites tied at "
          f"{np.median(T):.0f} frame)", logy=True)
    panel(axes[2], O, "mean occupancy", "C. occupancy separates them less well")

    fig.suptitle("EV71 2A, ligand x6738a, 6 replicates: does a single-frame MLP energy find "
                 "the waters the 2500-frame trajectory says are trapped?\n"
                 f"structural mean {E[S].mean():+.2f}, bulk mean {E[~S].mean():+.2f}, "
                 f"difference {E[S].mean()-E[~S].mean():+.2f} kcal/mol", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    fig.savefig(a.png, dpi=150)
    order = np.argsort(E)
    say(f"  strongest five: {[ids[i] for i in order[:5]]}")
    say(f"  structural ranks: " +
        ", ".join(f"{ids[i]} = {int(np.where(order == i)[0][0]) + 1} of {len(R)}"
                  for i in np.flatnonzero(S)))
    for lab, v in (("distinct waters", N), ("residence", T), ("occupancy", O)):
        say(f"  energy vs {lab:16s} rho {spearman(E, v):+.3f}")
    say(f"wrote {a.png}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
