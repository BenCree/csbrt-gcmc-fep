#!/usr/bin/env python
"""What one receptor's grand canonical run costs, and what the campaign therefore costs.

    python gcmc_cost.py --timings data/gcmc/*/timing.json --sites data/gcmc/*/sites.csv \
        --cells data/cells.csv --receptors data/receptors.csv \
        --out results/gcmc_cost.csv --report logs/gcmc_cost.txt --figure figures/gcmc_cost.png

The per-cell cost of GCMC water placement is not measured anywhere in this
project, and it is the only unknown in the campaign's price: docking is known at
7.6 s per cell on thira, measured over job 66901's 5,423 cells. So a pilot of a
few receptors runs first and this rule turns it into an hour count, which is
reported before anything is launched.

WHAT ONE ROW MEANS. One receptor's grand canonical run: how long each phase
took, how many candidate insertion and deletion moves were accepted, how many
waters the sphere held, and how many hydration sites came out of the clustering.
Seconds are wall clock on one GPU with nothing else on the card.

The figure is the thing the cost argument rests on: seconds against system size,
one point per receptor, so an extrapolation to 493 receptors is visible rather
than asserted.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

#: Measured on job 66901, 5,423 cells: gnina at exhaustiveness 8, 10 modes.
DOCK_SECONDS_PER_CELL = 7.6
#: Arms that need a new docking pass. dry and deposited are already on disk.
NEW_DOCKING_ARMS = 3


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--timings", nargs="+", required=True, type=Path)
    p.add_argument("--sites", nargs="+", required=True, type=Path)
    p.add_argument("--cells", required=True, type=Path)
    p.add_argument("--receptors", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--report", required=True, type=Path)
    p.add_argument("--figure", required=True, type=Path)
    return p.parse_args(argv)


def main(argv=None) -> int:
    a = parse_args(argv)
    rows = []
    for t in a.timings:
        d = json.loads(Path(t).read_text())
        d["receptor"] = Path(t).parent.name
        s = pd.read_csv(Path(t).parent / "sites.csv")
        d["n_sites_occ_ge_0p8"] = int((s.occupancy >= 0.8).sum())
        d["max_occupancy"] = float(s.occupancy.max()) if len(s) else float("nan")
        d["median_site_dist_to_centre"] = (float(s.dist_to_centre.median())
                                           if len(s) else float("nan"))
        d.pop("sphere_centre_A", None)
        rows.append(d)
    df = pd.DataFrame(rows).sort_values("receptor")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out, index=False)

    cells = pd.read_csv(a.cells)
    recs = pd.read_csv(a.receptors)
    n_rec, n_cells = len(recs), len(cells)
    sec = df.seconds_total
    gcmc_h = n_rec * sec.median() / 3600.0
    dock_h = NEW_DOCKING_ARMS * n_cells * DOCK_SECONDS_PER_CELL / 3600.0

    lines = [
        f"GCMC pilot: {len(df)} receptors",
        f"  seconds per receptor: median {sec.median():.1f}, "
        f"min {sec.min():.1f}, max {sec.max():.1f}",
        f"  build {df.seconds_build.median():.1f} s, equilibration "
        f"{df.seconds_equil.median():.1f} s, production "
        f"{df.seconds_production.median():.1f} s, clustering "
        f"{df.seconds_cluster.median():.1f} s (medians)",
        f"  system atoms: median {df.n_system_atoms.median():.0f} "
        f"({df.n_protein_atoms.median():.0f} protein, frozen)",
        f"  Adams B: median {df.adams_B.median():.3f}",
        f"  candidate moves accepted: median "
        f"{100*df.acceptance_rate.median():.2f}% of "
        f"{df.gcmc_moves_attempted.median():.0f}",
        f"  waters in sphere: median {df.mean_waters_in_sphere.median():.2f} "
        f"(SD across samples {df.sd_waters_in_sphere.median():.2f})",
        f"  hydration sites found: median {df.n_sites.median():.0f}, "
        f"of which occupancy >= 0.5: {df.n_sites_occ_ge_0p5.median():.0f}, "
        f">= 0.8: {df.n_sites_occ_ge_0p8.median():.0f}",
        "",
        f"CAMPAIGN, at the pilot's median: {n_rec} receptors, {n_cells} cells",
        f"  GCMC placement   {gcmc_h:7.1f} GPU-h  ({n_rec} runs)",
        f"  docking          {dock_h:7.1f} GPU-h  ({NEW_DOCKING_ARMS} arms x "
        f"{n_cells} cells x {DOCK_SECONDS_PER_CELL} s)",
        f"  total            {gcmc_h + dock_h:7.1f} GPU-h",
        f"  per-cell GCMC cost, amortised: "
        f"{n_rec * sec.median() / n_cells:.1f} s per cell",
    ]
    report = "\n".join(lines)
    a.report.parent.mkdir(parents=True, exist_ok=True)
    a.report.write_text(report + "\n")
    print(report, flush=True)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
    ax[0].scatter(df.n_system_atoms, df.seconds_total, s=42, color="#1f77b4")
    ax[0].axhline(sec.median(), ls="--", lw=1, color="0.4",
                  label=f"median {sec.median():.0f} s")
    ax[0].set_xlabel("system atoms (protein frozen + TIP3P)")
    ax[0].set_ylabel("wall seconds, one GPU")
    ax[0].legend(frameon=False, fontsize=8)
    ax[1].scatter(df.mean_waters_in_sphere, df.n_sites, s=42, color="#d62728")
    ax[1].set_xlabel("mean waters in the 8 A sphere")
    ax[1].set_ylabel("hydration sites found")
    fig.suptitle(f"GCMC placement cost, A71EV2A, pilot of {len(df)} receptors "
                 f"of {n_rec}; one point is one receptor", fontsize=10)
    fig.tight_layout()
    a.figure.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.figure, dpi=150)
    return 0


if __name__ == "__main__":
    sys.exit(main())
