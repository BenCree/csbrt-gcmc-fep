#!/usr/bin/env python3
"""Pull and verify Stage-1 GCMC calibration and 12-task slice outputs into data/."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
from typing import Any

import numpy as np


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--remote-host", default="thira")
    parser.add_argument("--remote-root", default="/work/ben/hsp90_3rlp_single_target")
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--checker", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--skip-rsync", action="store_true")
    return parser.parse_args()


def sync_from_remote(host: str, remote_root: str, stage1_dir: Path) -> None:
    stage1_dir.mkdir(parents=True, exist_ok=True)
    for sub in ("calibration", "calibration_2k", "runs_slice"):
        subprocess.run(
            ["rsync", "-az", "--exclude", "*.dcd", "--exclude", "*.parquet", "--exclude", "*.npz", "--exclude", "*.bss",
             f"{host}:{remote_root.rstrip('/')}/{sub}/", str(stage1_dir / sub) + "/"],
            check=True,
        )


def main() -> None:
    opt = parse_args()
    out_dir = opt.out_dir.resolve()
    stage1_dir = out_dir / "stage1_pulled"
    if not opt.skip_rsync:
        sync_from_remote(opt.remote_host, opt.remote_root, stage1_dir)

    # 1. Calibration tables (keep 128017 50-attempt record + 2000-attempt run).
    cal_blocks_src = stage1_dir / "calibration" / "calibration_leak_blocks.csv"
    cal_stats_50_src = stage1_dir / "calibration" / "calibration_equil_stats.csv"
    cal_stats_2k_src = stage1_dir / "calibration_2k" / "calibration_equil_stats.csv"

    leak_rows = list(csv.DictReader(cal_blocks_src.open(newline="", encoding="utf-8")))
    with (out_dir / "calibration_leak_blocks.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["block", "mean_n"], lineterminator="\n")
        w.writeheader()
        w.writerows(leak_rows)

    stats_2k = list(csv.DictReader(cal_stats_2k_src.open(newline="", encoding="utf-8")))
    stats_50 = list(csv.DictReader(cal_stats_50_src.open(newline="", encoding="utf-8")))
    # Primary W10 table evaluates the calibrated 2,000-attempt window; save both records.
    with (out_dir / "calibration_equil_stats.csv").open("w", newline="", encoding="utf-8") as fh:
        fields = list(stats_2k[0].keys())
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in stats_2k:
            w.writerow(r)

    with (out_dir / "calibration_all_attempts.csv").open("w", newline="", encoding="utf-8") as fh:
        fields = ["attempts_per_cycle", *stats_2k[0].keys()]
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in stats_50:
            w.writerow({"attempts_per_cycle": 50, **r})
        for r in stats_2k:
            w.writerow({"attempts_per_cycle": 2000, **r})

    # 2. Slice 12 tasks: evaluate every task locally using check_hsp90_run.py.
    sys.path.insert(0, str(opt.checker.resolve().parent))
    from check_hsp90_run import check_run, load_json, parse_ddg

    manifest_rows = list(csv.DictReader(opt.manifest.open(newline="", encoding="utf-8"), delimiter="\t"))
    rng = np.random.default_rng(20261205)
    slice_rows: list[dict[str, Any]] = []
    for row in manifest_rows:
        run_dir = stage1_dir / "runs_slice" / row["water_mode"] / f"rep{row['replicate']}" / row["edge_id"]
        problems, facts = check_run(
            run_dir,
            expected_water_mode=row["water_mode"],
            expected_allow_ring_breaking=bool(int(row["allow_ring_breaking"])),
        )
        analysis = load_json(run_dir / "analysis.json") or {}
        ddg = parse_ddg(analysis)
        slice_rows.append({
            "task_id": int(row["task"]),
            "edge_id": row["edge_id"],
            "regime": row["regime"],
            "water_mode": row["water_mode"],
            "allow_ring_breaking": int(row["allow_ring_breaking"]),
            "accepted": 1 if not problems else 0,
            "calc_ddg_kcal": round(ddg, 6) if ddg is not None else "nan",
            "bound_adj_overlap_min": analysis.get("bound_adjacent_overlap_minimum", ""),
            "free_adj_overlap_min": analysis.get("free_adjacent_overlap_minimum", ""),
            "random_draw": float(rng.uniform(0.0, 1.0)),
            "problems": "; ".join(problems),
        })

    with (out_dir / "slice_runs.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(slice_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(slice_rows)

    accepted_n = sum(r["accepted"] for r in slice_rows)
    print(f"Pulled Stage-1: leak blocks={len(leak_rows)}, 2k moves={stats_2k[0]['accepted_gcmc_moves']}, slice accepted={accepted_n}/{len(slice_rows)}")
    if accepted_n != len(slice_rows):
        for r in slice_rows:
            if not r["accepted"]:
                print(f"  REFUSED task {r['task_id']}: {r['problems']}")


if __name__ == "__main__":
    main()
