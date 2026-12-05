#!/usr/bin/env python3
"""Summarise Stage-1 GCMC calibration windows (L1 leak check & W10 exchange check)."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--leak-csv", type=Path, required=True)
    parser.add_argument("--equil-csv", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--block-size", type=int, default=500)
    return parser.parse_args()


def read_titration(path: Path) -> list[dict[str, float]]:
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError(f"Empty titration CSV: {path}")
    return [{k: float(v) for k, v in r.items()} for r in rows]


def main() -> None:
    opt = parse_args()
    opt.out_dir.mkdir(parents=True, exist_ok=True)
    leak_rows = read_titration(opt.leak_csv)
    equil_rows = read_titration(opt.equil_csv)

    # Partition leak trajectory into contiguous blocks of block_size cycles.
    blocks: list[dict[str, object]] = []
    for idx in range(0, len(leak_rows), opt.block_size):
        chunk = leak_rows[idx : idx + opt.block_size]
        if len(chunk) < opt.block_size:
            continue
        mean_n = sum(r["sphere_waters"] for r in chunk) / len(chunk)
        blocks.append({"block": (idx // opt.block_size) + 1, "mean_n": round(mean_n, 6)})
    if not blocks:
        mean_n = sum(r["sphere_waters"] for r in leak_rows) / len(leak_rows)
        blocks.append({"block": 1, "mean_n": round(mean_n, 6)})

    with (opt.out_dir / "calibration_leak_blocks.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["block", "mean_n"])
        w.writeheader()
        w.writerows(blocks)

    final_equil = equil_rows[-1]
    accepted_moves = int(round(final_equil["accepted_moves"]))
    mean_equil_n = sum(r["sphere_waters"] for r in equil_rows) / len(equil_rows)

    with (opt.out_dir / "calibration_equil_stats.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["window_id", "accepted_gcmc_moves", "insertions", "deletions", "mean_sphere_waters"],
        )
        w.writeheader()
        w.writerow({
            "window_id": "3rlp_mu_equil",
            "accepted_gcmc_moves": accepted_moves,
            "insertions": int(round(final_equil["insertions"])),
            "deletions": int(round(final_equil["deletions"])),
            "mean_sphere_waters": round(mean_equil_n, 4),
        })

    overall_leak_mean = sum(float(b["mean_n"]) for b in blocks) / len(blocks)
    summary = {
        "status": "completed",
        "leak_b_minus28_mean_waters": round(overall_leak_mean, 6),
        "leak_blocks": len(blocks),
        "equil_accepted_gcmc_moves": accepted_moves,
        "equil_mean_sphere_waters": round(mean_equil_n, 4),
    }
    (opt.out_dir / "calibration.complete.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
