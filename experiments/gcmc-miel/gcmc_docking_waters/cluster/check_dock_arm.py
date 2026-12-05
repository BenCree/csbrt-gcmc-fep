#!/usr/bin/env python
"""Acceptance check for one docking arm: reads the rows, never counts the files.

    python cluster/check_dock_arm.py --arm gcmc_self \
        --outdir /work/ben/al_mace/results/gcmc_docking_waters/dock/gcmc_self \
        --manifest /work/ben/al_mace/datasets/claimcheck/gcmc_docking_waters/data/manifests/gcmc_self.csv

Exits 0 only if the arm actually produced usable dockings. ERRORS #285 is the
case this is written against: every row came back `failed=True` while the task
exited 0 and the output glob was satisfied, so a check that counts files passes
a campaign that produced nothing.

WHAT IS CHECKED, and each one can fail:

  1. Every cell in the manifest has a rank-1 row. A missing cell is a cell the
     array never docked, not a cell that docked badly.
  2. The failure rate is below `--max-failed`. Default 2%: job 66901 and job
     67952 both ran this worker at 0 failures over 5,423 and 2,200 cells, so
     anything above a couple of percent is a broken arm and not bad luck.
  3. No rank-1 RMSD is NaN or absurd. A pose 200 A from the crystal ligand is a
     frame error, not a docking result.
  4. The top-1 recovery rate is inside a stated envelope, 30% to 95%. The dry
     baseline is 69.4% on these cells and the deposited arm 63.9%; an arm at 5%
     or at 100% has not measured what it claims to have measured.

The envelope in (4) is deliberately wide. It is there to catch a broken arm, not
to decide the science, and a result inside it is not thereby endorsed.
"""

from __future__ import annotations

import argparse
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--arm", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--manifest", required=True, type=Path)
    p.add_argument("--max-failed", type=float, default=0.02)
    p.add_argument("--min-rate", type=float, default=30.0)
    p.add_argument("--max-rate", type=float, default=95.0)
    p.add_argument("--max-rmsd", type=float, default=200.0)
    return p.parse_args(argv)


def main(argv=None) -> int:
    a = parse_args(argv)
    files = sorted(glob.glob(str(a.outdir / "*.csv")))
    if not files:
        print(f"FAIL {a.arm}: no CSV under {a.outdir}")
        return 1
    df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    man = pd.read_csv(a.manifest)
    problems = []

    failed = df.drop_duplicates("cell").failed.astype(bool)
    frac_failed = float(failed.mean())
    if frac_failed > a.max_failed:
        problems.append(f"{100*frac_failed:.2f}% of cells failed, limit "
                        f"{100*a.max_failed:.2f}%")

    top1 = df[(df.gnina_rank == 1) & (~df.failed.astype(bool))]
    missing = set(man.cell) - set(top1.cell)
    if missing:
        problems.append(f"{len(missing)} of {len(man)} manifest cells have no "
                        f"rank-1 row, first {sorted(missing)[0]}")

    bad = top1[top1.rmsd.isna() | (top1.rmsd > a.max_rmsd) | (top1.rmsd < 0)]
    if len(bad):
        problems.append(f"{len(bad)} rank-1 rows have a NaN or absurd RMSD, "
                        f"max {np.nanmax(top1.rmsd):.1f} A")

    rate = 100.0 * (top1.rmsd < 2.0).mean() if len(top1) else float("nan")
    if not (a.min_rate <= rate <= a.max_rate):
        problems.append(f"top-1 recovery {rate:.2f}% is outside the "
                        f"[{a.min_rate}, {a.max_rate}] envelope")

    print(f"{a.arm}: {len(files)} chunk files, {df.cell.nunique()} cells, "
          f"{len(top1)} rank-1 rows, {100*frac_failed:.2f}% failed, "
          f"top-1 under 2 A = {rate:.2f}%, median RMSD "
          f"{top1.rmsd.median():.2f} A")
    if len(top1):
        d = top1[top1.cell.isin(set(man[man.diagonal].cell))]
        print(f"  diagonal {100*(d.rmsd < 2).mean():.2f}% on {len(d)} cells; "
              f"off-diagonal {100*(top1[~top1.cell.isin(set(d.cell))].rmsd < 2).mean():.2f}%")
    if problems:
        print(f"FAIL {a.arm}:")
        for p in problems:
            print("  " + p)
        return 1
    print(f"ACCEPTANCE CHECK PASSED for {a.arm}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
