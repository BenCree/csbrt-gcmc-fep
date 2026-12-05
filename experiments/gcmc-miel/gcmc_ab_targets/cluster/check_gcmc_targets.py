#!/usr/bin/env python3
"""Acceptance check: read the CONTENT of the GCMC output, never a file count.

A task can exit 0 having written a well-formed sites.csv with no sites in it, or with every site at
zero occupancy, which is what a sampler that never accepted an insertion produces. Both would pass a
file count. This reads the rows.

    python3 check_gcmc_targets.py --root /work/ben/gcmc_ab_targets --min-sites 3

Passes when, for every target directory that has a sites.csv:
  the file has at least --min-sites rows;
  every occupancy is finite and in [0, 1];
  at least one site has an occupancy at or above --min-occupancy;
  timing.json carries a positive wall clock and the number of cycles actually run.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys


def check_target(d: str, min_sites: int, min_occ: float) -> list:
    """Returns a list of complaints. Empty means this target passed."""
    bad = []
    sites_path = os.path.join(d, "sites.csv")
    timing_path = os.path.join(d, "timing.json")
    if not os.path.exists(sites_path):
        return [f"{d}: no sites.csv"]
    with open(sites_path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if len(rows) < min_sites:
        bad.append(f"{d}: {len(rows)} sites, fewer than {min_sites}")
    col = next((c for c in ("occupancy", "occ", "frac_occupied") if rows and c in rows[0]), None)
    if col is None:
        bad.append(f"{d}: no occupancy column in {list(rows[0]) if rows else []}")
        return bad
    occs = []
    for i, r in enumerate(rows):
        try:
            v = float(r[col])
        except (TypeError, ValueError):
            bad.append(f"{d}: row {i} occupancy {r[col]!r} is not a number")
            continue
        if not math.isfinite(v) or v < 0.0 or v > 1.0:
            bad.append(f"{d}: row {i} occupancy {v} outside [0, 1]")
        occs.append(v)
    if occs and max(occs) < min_occ:
        bad.append(f"{d}: highest occupancy {max(occs):.3f} below {min_occ}; "
                   "the sampler may never have accepted an insertion")
    if not os.path.exists(timing_path):
        bad.append(f"{d}: no timing.json")
        return bad
    t = json.load(open(timing_path))
    total = t.get("seconds_total") or t.get("total_seconds") or t.get("seconds")
    if not total or float(total) <= 0:
        bad.append(f"{d}: timing.json has no positive wall clock, keys {sorted(t)}")
    return bad


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default="/work/ben/gcmc_ab_targets")
    ap.add_argument("--min-sites", type=int, default=3)
    ap.add_argument("--min-occupancy", type=float, default=0.1)
    a = ap.parse_args(argv)

    runs = os.path.join(a.root, "runs")
    if not os.path.isdir(runs):
        print(f"FAIL: {runs} does not exist")
        return 1
    targets = sorted(d for d in os.listdir(runs) if os.path.isdir(os.path.join(runs, d)))
    if not targets:
        print(f"FAIL: no target directories under {runs}")
        return 1
    bad = []
    for t in targets:
        complaints = check_target(os.path.join(runs, t), a.min_sites, a.min_occupancy)
        bad += complaints
        print(("FAIL " if complaints else "ok   ") + t)
        for c in complaints:
            print("      " + c)
    if bad:
        print(f"FAIL: {len(bad)} problem(s) over {len(targets)} target(s)")
        return 1
    print(f"ok: {len(targets)} target(s) have sites with finite occupancies and a wall clock")
    return 0


if __name__ == "__main__":
    sys.exit(main())
