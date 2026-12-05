"""TP, FP, FN per receptor for GCMC sites (occupancy >= 0.5) against MD-occupied sites (md_occupancy >= 0.5).
One bar = one receptor; the number above is F1; receptors with no MD-occupied site are marked. TN are not drawn."""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument("--table", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
d = pd.read_csv(a.table)
fig, ax = plt.subplots(figsize=(10.5, 4.4), dpi=170)
x = np.arange(len(d))
ax.bar(x, d.tp, color="#1B4FD8", label="TP: GCMC site and MD keeps a water (>= 0.5)")
ax.bar(x, d.fp, bottom=d.tp, color="#C9A84C", label="FP: GCMC site, MD does not")
ax.bar(x, -d.fn, color="#C03A2B", label="FN: MD keeps a water, GCMC rated the site below 0.5")
for xi, (tp, fp, f1, n) in enumerate(zip(d.tp, d.fp, d.f1, d.n_md_occupied)):
    ax.text(xi, tp + fp + 0.4, f"{f1:.2f}" if n > 0 else "none", ha="center", fontsize=7)
ax.axhline(0, color="#0A0C14", lw=0.8)
ax.set_xticks(x); ax.set_xticklabels(d.receptor, rotation=60, fontsize=8)
ax.set_ylabel("candidate sites"); ax.legend(fontsize=7.5, frameon=False)
ax.set_title(f"GCMC sites against MD occupancy, {len(d)} PLA15 receptors, {int(d.n_sites.sum())} candidate sites (GCMC occupancy >= 0.2); number above bar: F1, 'none' = MD holds no site at 0.5", fontsize=8.5)
fig.tight_layout(); fig.savefig(a.out, facecolor="white")
