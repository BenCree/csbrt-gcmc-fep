#!/usr/bin/env python
"""The figure for gcmc_conformation: what the sampler moved, and where.

Three panels, one per edge, never one bar averaging edges. Each plots the points
themselves: the between-arm change in per-residue C-alpha fluctuation against the
distance from that residue to the GCMC sphere centre. The seed-only envelope is
drawn on the SAME axes as the baseline, because a between-arm change is only
readable against what a change of seed alone does. The 10 A sampling radius is
marked, since the mechanism claim is that the change lives inside it.

The fourth panel is the side-chain result: the chi1 rotamer occupancy shift
between arms against the same shift between seeds, one point per pocket side
chain, with the identity line. Points above it are residues whose modelled
rotamer depends on whether the water was sampled, and they are labelled by name
because the identity of the residue is the useful output.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

SPHERE_R = 10.0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--residues", type=Path, required=True)
    ap.add_argument("--pocket", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    a = ap.parse_args()

    res = pd.read_csv(a.residues)
    pk = pd.read_csv(a.pocket)
    edges = sorted(res["edge"].unique()) if len(res) else []

    fig, axes = plt.subplots(1, max(len(edges) + 1, 2), figsize=(4.2 * (len(edges) + 1), 4.0))
    axes = list(axes)

    for ax, edge in zip(axes, edges):
        d = res[res.edge == edge]
        ax.scatter(d.dist_to_sphere_A, d.null_delta_A, s=14, c="#999999",
                   label="seed only (off replicates)", zorder=2)
        ax.scatter(d.dist_to_sphere_A, d.arm_delta_A, s=16, c="#B22222",
                   label="GCMC on against off", zorder=3)
        ax.axvline(SPHERE_R, ls="--", lw=1, c="#333333")
        ax.text(SPHERE_R, ax.get_ylim()[1], " 10 A sphere", va="top", fontsize=7)
        ax.set_xlabel("distance to sphere centre / A")
        ax.set_ylabel("change in C-alpha RMSF / A")
        ax.set_title(f"{edge}\n{len(d)} residues, {d.block.nunique()} blocks", fontsize=9)
        ax.legend(fontsize=7, frameon=False)

    ax = axes[len(edges)]
    if len(pk):
        lim = max(pk.chi1_shift.max(), pk.chi1_null.max(), 0.05) * 1.1
        ax.plot([0, lim], [0, lim], ls="--", lw=1, c="#333333", label="identity")
        ax.scatter(pk.chi1_null, pk.chi1_shift, s=18, c="#1f4e79")
        for _, r in pk[pk.chi1_shift > pk.chi1_null].iterrows():
            ax.annotate(f"{r.resname}{r.resid}", (r.chi1_null, r.chi1_shift),
                        fontsize=6, xytext=(2, 2), textcoords="offset points")
        ax.set_xlim(0, lim)
        ax.set_ylim(0, lim)
        ax.legend(fontsize=7, frameon=False)
    ax.set_xlabel("chi1 shift between seeds (total variation)")
    ax.set_ylabel("chi1 shift between arms (total variation)")
    ax.set_title(f"pocket side chains\n{len(pk)} rows, resampled by pocket_residue", fontsize=9)

    fig.suptitle(
        "GCMC on against off, EV-A71 2A, "
        f"{len(edges)} edges, {len(res)} residue rows, {res['block'].nunique() if len(res) else 0} "
        "blocks resampled; one on replicate against three off replicates",
        fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=200)

    msg = (f"wrote {a.out} from {len(res)} residue rows and {len(pk)} pocket rows "
           f"over {len(edges)} edges")
    print(msg)
    a.report.write_text(msg + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
