"""Draw the water-displacement comparison measured by `measure_water_delta.py`.

Panel A: waters within the shell of residue 11, wild type against A11N. A water
genuinely expelled by the mutation shows as a shorter mutant bar.
Panel B: the same question with no threshold, the cumulative distribution of
distance from each WT water to the nearest A11N water. A conserved network piles
up near zero; an expelled water sits alone in the right tail.
"""
from __future__ import annotations
import argparse, csv, sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--delta", required=True)
    ap.add_argument("--tolerance", type=float, default=1.5)
    ap.add_argument("--png", required=True); ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    rows = list(csv.DictReader(open(a.delta)))
    by = defaultdict(list)
    for r in rows:
        by[(r["ligand"], r["wt_pdb"], r["mut_pdb"], int(r["n_wt_waters"]),
            int(r["n_mut_waters"]), float(r["ca_rmsd_A"]))].append(float(r["nn_dist_A"]))
    keys = sorted(by)
    shell = rows[0]["shell_A"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.1))
    x = np.arange(len(keys))
    ax1.bar(x - 0.2, [k[3] for k in keys], 0.38, label="wild type", color="#4a7fb5")
    ax1.bar(x + 0.2, [k[4] for k in keys], 0.38, label="A11N", color="#c0504d")
    for i, k in enumerate(keys):
        gone = int((np.array(by[k]) > a.tolerance).sum())
        ax1.text(i, max(k[3], k[4]) + 0.6, f"WT-only {gone}", ha="center", fontsize=9)
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"{k[0]}\n{k[1]}/{k[2]}\nCA RMSD {k[5]:.2f} $\\AA$" for k in keys])
    ax1.set_ylabel(f"waters within {shell} $\\AA$ of residue 11")
    ax1.set_title("A. does the mutation remove a water?\ncounts either side, deposited coordinates")
    ax1.legend()

    for k in keys:
        d = np.sort(by[k])
        ax2.step(d, np.arange(1, len(d) + 1) / len(d), where="post",
                 marker=".", label=f"{k[0]} (n={len(d)})")
    ax2.axvline(a.tolerance, color="k", ls="--", lw=1)
    ax2.text(a.tolerance * 1.05, 0.06, f"tolerance {a.tolerance} $\\AA$", fontsize=8)
    ax2.set_xlabel("distance from each WT water to the nearest A11N water / $\\AA$")
    ax2.set_ylabel("cumulative fraction of WT waters")
    ax2.set_title("B. the same question without a threshold\na conserved network piles up at zero")
    ax2.legend(fontsize=8, loc="lower right")

    fig.suptitle("SiaP A11N, Darby 2019, three temperature-matched pairs superposed on CA. "
                 "The mutation costs 1400-fold by ITC and makes no ligand contact.",
                 fontsize=10.5)
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    fig.savefig(a.png, dpi=150)
    for k in keys:
        d = np.array(by[k])
        say(f"  {k[0]:5s} WT {k[3]:2d} MUT {k[4]:2d}  WT-only {int((d > a.tolerance).sum())}  "
            f"median NN {np.median(d):.2f} A  max NN {d.max():.2f} A")
    say(f"wrote {a.png}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
