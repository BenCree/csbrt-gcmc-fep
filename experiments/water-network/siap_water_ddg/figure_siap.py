"""Three panels: method agreement, the paired difference, and where the water ranks.

Every experiment here aims at a scatter. Panel A is the claim S1 test drawn as
points, one per pocket water, UMA against MACE-OFF, split by protonation route
so the two preparations are visible rather than averaged. Panel B is the paired
difference against the one measured value there is, 4.4 kcal/mol by ITC for the
Neu5Ac pair. Panel C shows every water of each WT pocket ranked by interaction
energy with the water nearest the mutated residue marked, which is the "does it
get picked out" question drawn rather than asserted.
"""
from __future__ import annotations
import argparse, csv, sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

MEASURED_SLB = 4.4


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--waters", required=True); ap.add_argument("--pairs", required=True)
    ap.add_argument("--displaced", required=True)
    ap.add_argument("--png", required=True); ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    W = [r for r in csv.DictReader(open(a.waters)) if r["term"] == "water"]
    P = list(csv.DictReader(open(a.pairs)))
    D = list(csv.DictReader(open(a.displaced)))
    prots = sorted({r["protonation"] for r in W})
    colours = {p: c for p, c in zip(prots, ("#1f77b4", "#d62728"))}

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.4))

    ax = axes[0]
    for p in prots:
        g = [r for r in W if r["protonation"] == p]
        x = [float(r["e_int_uma"]) for r in g]
        y = [float(r["e_int_mace_off"]) for r in g]
        ax.scatter(x, y, s=16, alpha=0.65, color=colours[p], label=f"{p} (n={len(g)})")
    lo = min(list(ax.get_xlim()) + list(ax.get_ylim()))
    hi = max(list(ax.get_xlim()) + list(ax.get_ylim()))
    ax.plot([lo, hi], [lo, hi], "k--", lw=1, label="y = x")
    ax.set_xlabel("UMA per-water $E_{int}$ / kcal mol$^{-1}$")
    ax.set_ylabel("MACE-OFF23 per-water $E_{int}$ / kcal mol$^{-1}$")
    ax.set_title("A. do two potentials agree which waters are bound?\n(claim S1, one point per pocket water)")
    ax.legend(fontsize=8, loc="upper left")

    ax = axes[1]
    lig = sorted({r["ligand"] for r in P})
    xs = np.arange(len(lig))
    for i, (meth, mark) in enumerate((("uma", "o"), ("mace_off", "s"))):
        for p in prots:
            for arm, fill in (("ddg_water_blind", "none"), ("ddg_water_aware", "full")):
                v = []
                for L in lig:
                    m = [r for r in P if r["ligand"] == L and r["method"] == meth
                         and r["protonation"] == p]
                    v.append(float(m[0][arm]) if m else np.nan)
                ax.plot(xs + (i - 0.5) * 0.14, v, mark, color=colours[p], fillstyle=fill,
                        ms=8, ls="none",
                        label=f"{meth}, {p}, {'aware' if fill=='full' else 'blind'}")
    ax.axhline(MEASURED_SLB, color="k", lw=1.5)
    ax.text(len(lig) - 0.6, MEASURED_SLB, " measured 4.4 (ITC, Neu5Ac)", va="bottom",
            ha="right", fontsize=8)
    ax.axhline(0, color="grey", lw=0.6)
    ax.set_xticks(xs); ax.set_xticklabels(lig)
    ax.set_ylabel(r"$\Delta\Delta G$ = WT $-$ A11N / kcal mol$^{-1}$")
    ax.set_title("B. the paired difference\nfilled = water aware, open = water blind")
    ax.legend(fontsize=6, ncol=2)

    ax = axes[2]
    for j, p in enumerate(prots):
        for k, meth in enumerate(("uma", "mace_off")):
            col = f"e_int_{meth}"
            for L in sorted({r["ligand"] for r in P}):
                wt = [r for r in P if r["ligand"] == L][0]["wt_pdb"]
                g = sorted((r for r in W if r["pdb"] == wt and r["protonation"] == p),
                           key=lambda r: float(r[col]))
                if not g:
                    continue
                y = [float(r[col]) for r in g]
                off = j * 0.22 + k * 0.1
                ax.plot(np.arange(1, len(y) + 1) + off, y, ".", ms=4, alpha=0.5,
                        color=colours[p])
                d = [r for r in D if r["wt_pdb"] == wt and r["protonation"] == p
                     and r["method"] == meth]
                if d:
                    rank = int(d[0]["rank_of_n"].split()[0])
                    ax.plot([rank + off], [float(d[0]["e_int_kcal"])], "*", ms=15,
                            color=colours[p], markeredgecolor="k", markeredgewidth=0.6)
    ax.set_xlabel("rank among that pocket's waters, most negative first")
    ax.set_ylabel("per-water $E_{int}$ / kcal mol$^{-1}$")
    ax.set_title("C. is the water nearest residue 11 picked out?\nstars mark it")

    fig.suptitle("SiaP, Darby 2019: 7 structures, 3 matched WT/A11N pairs, "
                 f"{len({r['pdb'] for r in W})} pockets, {len(W)} water rows, "
                 "2 protonation routes x 2 potentials", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(a.png, dpi=150)
    say(f"wrote {a.png}: {len(W)} water rows, {len(P)} pair rows, {len(D)} displaced rows")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
