"""Figures for gcmc_placement_f1, drawn by the same workflow as the tables.

f1_scatter.png : per receptor, F1 of GCMC against the random control's mean F1 (left) and against the
                 polar-contact standard (right); one point is one receptor; y = x; free and frozen runs.
f1_counts.png  : per receptor, TP, FP and FN of the GCMC sites, with the F1 above each bar.
burial.png     : burial against being found (deposited waters) and against being correct (GCMC sites).
The dataset and its size are on every figure.
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BLUE, GOLD, RED, INK = "#1B4FD8", "#C9A84C", "#C03A2B", "#0A0C14"


def scatter(data: Path, out: Path):
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 8.2), dpi=170)
    for r, run in enumerate(("free", "frozen")):
        d = pd.read_csv(data / f"f1_{run}.csv")
        for c, (col, lab, colr) in enumerate((("f1_random_mean", "random control, mean of 200 draws", GOLD), ("f1_std", "polar-contact standard", RED))):
            ax = axes[r, c]
            ax.plot([0, 1], [0, 1], color="#8B91B0", lw=1)
            ax.scatter(d[col], d.f1_gcmc, s=46, color=BLUE if c == 0 else BLUE, edgecolor="white", zorder=3)
            for _, row in d.iterrows():
                ax.annotate(row.receptor, (row[col], row.f1_gcmc), fontsize=6.5, xytext=(3, 3), textcoords="offset points")
            wins = int((d.f1_gcmc > d[col]).sum()); losses = int((d.f1_gcmc < d[col]).sum())
            ax.set_xlabel(f"F1 of the {lab}"); ax.set_ylabel("F1 of GCMC sites (occupancy >= 0.5)")
            ax.set_title(f"{run} run: above y = x in {wins}, below in {losses} of {len(d)} receptors", fontsize=9)
            ax.set_xlim(-0.02, 0.8); ax.set_ylim(-0.02, 0.8)
    fig.suptitle("GCMC water placement, F1 against deposited crystal waters; one point = one receptor\n"
                 "water_placement receptors with deposited waters: free 14, frozen 7 (3G0W has none); one-to-one matching within 1.4 A", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94)); fig.savefig(out, facecolor="white"); plt.close(fig)


def counts(data: Path, out: Path):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), dpi=170, gridspec_kw={"width_ratios": [14, 7]})
    for ax, run in zip(axes, ("free", "frozen")):
        d = pd.read_csv(data / f"f1_{run}.csv")
        x = np.arange(len(d))
        ax.bar(x, d.tp_gcmc, color=BLUE, label="TP (matched)")
        ax.bar(x, d.fp_gcmc, bottom=d.tp_gcmc, color=GOLD, label="FP (no deposited water within 1.4 A)")
        ax.bar(x, -d.fn_gcmc, color=RED, label="FN (deposited water missed)")
        for xi, (tp, fp, f1) in enumerate(zip(d.tp_gcmc, d.fp_gcmc, d.f1_gcmc)):
            ax.text(xi, tp + fp + 0.4, f"{f1:.2f}", ha="center", fontsize=7)
        ax.axhline(0, color=INK, lw=0.8)
        ax.set_xticks(x); ax.set_xticklabels(d.receptor, rotation=60, fontsize=7)
        ax.set_ylabel("sites or waters"); ax.set_title(f"{run} run, {len(d)} receptors (number above bar: F1)", fontsize=9)
    axes[0].legend(fontsize=7, frameon=False)
    fig.suptitle("GCMC sites at occupancy >= 0.5: true positives, false positives and false negatives per receptor", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(out, facecolor="white"); plt.close(fig)


def burial(data: Path, out: Path):
    fig, axes = plt.subplots(2, 2, figsize=(9.5, 7.6), dpi=170)
    rng = np.random.default_rng(0)
    for r, run in enumerate(("free", "frozen")):
        bw = pd.read_csv(data / f"burial_waters_{run}.csv"); bs = pd.read_csv(data / f"burial_sites_{run}.csv")
        for ax, d, y, ylab, ttl in ((axes[r, 0], bw, "found_gcmc", "found by a GCMC site (1) or missed (0)", f"deposited waters, n = {len(bw)}"),
                                    (axes[r, 1], bs, "is_tp", "matches a deposited water (1) or not (0)", f"GCMC sites at occupancy >= 0.5, n = {len(bs)}")):
            ax.scatter(d.burial_4p5, d[y] + rng.uniform(-0.04, 0.04, len(d)), s=16, color=BLUE, alpha=0.6)
            ax.set_xlabel("burial: receptor heavy atoms within 4.5 A"); ax.set_ylabel(ylab, fontsize=8)
            ax.set_title(f"{run} run: {ttl}", fontsize=9)
    fig.suptitle("Burial against placement success, water_placement receptors; one point = one water or one site", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig(out, facecolor="white"); plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--data", type=Path, required=True); ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(); a.out.mkdir(parents=True, exist_ok=True)
    scatter(a.data, a.out / "f1_scatter.png"); counts(a.data, a.out / "f1_counts.png"); burial(a.data, a.out / "burial.png")
