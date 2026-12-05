"""The paired water term, once the large parts cancel.

A per-water energy keeps the protein-water interaction, which is large and scales
with how many waters the crystallographer modelled, so summing it over a pocket
gives a paired difference dominated by water COUNT: on SiaP it turned a measured
4.4 kcal/mol into -161 to -259. The DRY/WET arms cancel that exactly, because
every water enters both terms of the wet arm.

Panel A: the three matched pairs, WT minus A11N, against the one measured value
there is. Four conditions per ligand, two protonation routes by two potentials,
so the spread within a ligand is the reproducibility of the calculation.
Panel B: the same result against the water-count difference, which is the control
that says whether any of it is bookkeeping. Four of the twelve conditions have
IDENTICAL counts either side, and those are the ones that settle it.
"""
from __future__ import annotations
import argparse, csv, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

MEASURED = 4.4


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--png", required=True); ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    R = list(csv.DictReader(open(a.pairs)))
    ligs = sorted({r["ligand"] for r in R})
    style = {("pdb2pqr", "uma"): ("o", "#1f4e79"), ("pdb2pqr", "mace_off"): ("s", "#4a7fb5"),
             ("pdbfixer", "uma"): ("^", "#8b2f2c"), ("pdbfixer", "mace_off"): ("v", "#c0504d")}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4))

    for i, lig in enumerate(ligs):
        for r in [x for x in R if x["ligand"] == lig]:
            m, c = style[(r["protonation"], r["method"])]
            ax1.plot(i, float(r["ddg_water"]), m, color=c, ms=10, alpha=0.9)
    ax1.axhline(MEASURED, color="k", lw=1.6)
    ax1.text(len(ligs) - 0.55, MEASURED + 1.5, f"measured {MEASURED} (ITC, Neu5Ac)",
             ha="right", fontsize=9)
    ax1.axhline(0, color="grey", lw=0.7)
    ax1.set_xticks(range(len(ligs)))
    ax1.set_xticklabels([f"{l}\n{[x['note'] for x in R if x['ligand']==l][0][:22]}" for l in ligs],
                        fontsize=8.5)
    ax1.set_ylabel(r"$\Delta\Delta G_{water}$ = WT $-$ A11N / kcal mol$^{-1}$")
    ax1.set_title("A. the ligand-water term, WET $-$ DRY\n"
                  "4 conditions per ligand: 2 protonations x 2 potentials")
    from matplotlib.lines import Line2D
    ax1.legend(handles=[Line2D([], [], marker=m, color=c, ls="none", ms=8,
                               label=f"{p}, {me}") for (p, me), (m, c) in style.items()],
               fontsize=7.5, loc="lower left")

    for r in R:
        dn = int(r["n_wat_wt"]) - int(r["n_wat_mut"])
        m, c = style[(r["protonation"], r["method"])]
        ax2.plot(dn, float(r["ddg_water"]), m, color=c, ms=10, alpha=0.9)
    ax2.axhline(MEASURED, color="k", lw=1.6)
    ax2.axvline(0, color="k", ls="--", lw=1.2)
    ax2.text(0.06, ax2.get_ylim()[1] * 0.9, "identical water\ncount either side",
             fontsize=8.5)
    ax2.set_xlabel("water-count difference, WT $-$ A11N")
    ax2.set_ylabel(r"$\Delta\Delta G_{water}$ / kcal mol$^{-1}$")
    ax2.set_title("B. is any of it bookkeeping?\npoints on the dashed line have no count "
                  "difference at all")

    slb = [float(r["ddg_water"]) for r in R if r["ligand"] == "SLB"]
    fig.suptitle("SiaP A11N, Darby 2019: an MLP ligand-water term against a measured 4.4 "
                 f"kcal/mol.\nOn the ITC pair, {min(slb):+.2f} to {max(slb):+.2f} across two "
                 "potentials and two preparations: the sign is right, the magnitude is "
                 "about sevenfold too large.", fontsize=10.5)
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    fig.savefig(a.png, dpi=150)
    say(f"  SLB {min(slb):+.2f} to {max(slb):+.2f}, spread {max(slb)-min(slb):.2f}, "
        f"measured {MEASURED}")
    zero = [r for r in R if int(r["n_wat_wt"]) == int(r["n_wat_mut"])]
    say(f"  conditions with identical water counts: {len(zero)} of {len(R)}")
    say(f"wrote {a.png}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
