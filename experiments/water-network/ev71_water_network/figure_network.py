"""Occupancy hides two different physics. Exchange separates them.

Panel A: occupancy against exchange rate, one point per site. A site can be wet
80% of the time because ONE water never leaves, or because a different molecule
is there every frame. Those are a structural water and bulk solvent, and
occupancy alone, which is what every hydration-site method reports, cannot tell
them apart.
Panel B: how many distinct molecules visit each site, against occupancy. The
same separation, counted rather than rated.
Panel C: pairwise occupancy coupling, the phi coefficient between every pair of
sites averaged over runs. This is whether the sites form a network at all.
"""
from __future__ import annotations
import argparse, csv, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sites", required=True); ap.add_argument("--pairs", required=True)
    ap.add_argument("--png", required=True); ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    S = list(csv.DictReader(open(a.sites)))
    P = list(csv.DictReader(open(a.pairs)))
    occ = np.array([float(r["mean_occupancy"]) for r in S])
    exc = np.array([float(r["mean_exchanges_per_1000_frames"]) for r in S])
    nwat = np.array([float(r["mean_n_distinct_waters"]) for r in S])
    res = np.array([float(r["median_residence_frames"]) for r in S])
    brg = np.array([float(r["mean_bridge_fraction"]) for r in S])
    ids = [r["site_id"] for r in S]
    phi = np.array([float(r["mean_phi"]) for r in P])

    fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.2))

    ax = axes[0]
    sc = ax.scatter(occ, exc, s=40 + 400 * brg, c=np.log10(res + 1), cmap="viridis_r",
                    edgecolors="k", linewidths=0.4)
    for i, sid in enumerate(ids):
        if exc[i] < 1 or exc[i] > 60 or occ[i] > 0.75:
            ax.annotate(sid, (occ[i], exc[i]), fontsize=7.5,
                        xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel("mean occupancy"); ax.set_ylabel("exchanges per 1000 frames")
    ax.set_title("A. two kinds of site, one occupancy\n"
                 "marker size = bridge fraction, colour = log residence")
    fig.colorbar(sc, ax=ax, label="$\\log_{10}$(median residence, frames + 1)")

    ax = axes[1]
    ax.scatter(occ, nwat, s=34, color="#c0504d", edgecolors="k", linewidths=0.3)
    for i, sid in enumerate(ids):
        if nwat[i] < 5 or nwat[i] > 300:
            ax.annotate(sid, (occ[i], nwat[i]), fontsize=7.5,
                        xytext=(4, 3), textcoords="offset points")
    ax.set_yscale("log")
    ax.set_xlabel("mean occupancy")
    ax.set_ylabel("distinct water molecules visiting the site (log)")
    ax.set_title("B. one water or five hundred?\nthe same occupancy, opposite physics")

    ax = axes[2]
    ax.hist(phi, bins=44, color="#4a7fb5", edgecolor="k", linewidth=0.3)
    ax.axvline(0, color="grey", lw=0.8)
    for t in (-0.3, 0.3):
        ax.axvline(t, color="k", ls="--", lw=1)
    strong = int((np.abs(phi) > 0.3).sum())
    ax.set_xlabel("occupancy coupling between site pairs, mean $\\phi$")
    ax.set_ylabel(f"site pairs (n = {len(phi)})")
    ax.set_title(f"C. is there a network?\n{strong} of {len(phi)} pairs exceed "
                 f"$|\\phi| = 0.3$; median {np.median(phi):+.3f}")

    fig.suptitle("EV71 2A hydration sites: 33 sites, 32 ligands x 6 replicates = 192 runs, "
                 "2500 frames each. Computed from recorded per-frame water identity; "
                 "no new simulation.", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(a.png, dpi=150)
    say(f"  never exchange (0 per 1000 frames): "
        f"{[ids[i] for i in range(len(ids)) if exc[i] == 0]}")
    say(f"  more than 100 distinct waters: "
        f"{[ids[i] for i in range(len(ids)) if nwat[i] > 100]}")
    say(f"  coupling: median {np.median(phi):+.3f}, |phi|>0.3 in {strong} of {len(phi)}, "
        f"most negative {phi.min():+.3f}")
    say(f"wrote {a.png}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
