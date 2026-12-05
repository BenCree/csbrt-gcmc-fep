#!/usr/bin/env python3
"""Join the sampler's own per-cycle report to the geometric per-frame count, cycle by cycle.

THIS TABLE IS THE KNOWN-ANSWER CLAIM. `n_sphere_loch` is `GCMCSampler.num_waters()`, written
to stdout once per production cycle by the sampler itself. `n_sphere_geometric` is water
oxygens within the GCMC sphere of the ligand centroid, counted afterwards from the production
DCD with the exact minimum image and that frame's inactive ghost residues excluded. Different
code, different files, one quantity. A rank correlation of 1.0 between them is what licenses
reading either as a water count; anything less says the ghost exclusion, the frame join, the
sphere centre or the periodic imaging is wrong, and which it is has to be established before
any other number in the arm is read.

THE JOIN IS ON THE CYCLE INDEX AND IT IS CHECKED, NOT ASSUMED. `ev71_production.py` writes one
DCD frame and calls `print_sampler` once per cycle, in that order, so frame k and sampler line
k + 1 describe the same cycle. If the two files disagree about how many cycles there were, this
refuses rather than truncating to the shorter: a silently trimmed join is how a broken
correspondence passes a correlation test.

A KEY IN TWO FORMATS IS CANONICALISED, NEVER AN ERROR: the geometric trace numbers frames from
0 and the sampler numbers cycles from 1, and both are carried on every row so the offset is
visible rather than implied.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def options() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sampler-trace", type=Path, required=True)
    parser.add_argument("--geometric-trace", type=Path, required=True)
    parser.add_argument(
        "--geometric-column",
        required=True,
        help="The column in the geometric trace holding the sphere water count",
    )
    parser.add_argument(
        "--geometric-change-column",
        required=True,
        help="The column holding the per-frame change in the geometric sphere count",
    )
    parser.add_argument("--arm", required=True)
    parser.add_argument(
        "--blocks",
        type=int,
        required=True,
        help=(
            "Block count, so the table carries the `block` column every claim on it resamples. "
            "H6 declares `resampling_unit = \"block\"` and without this column `relate` has "
            "nothing to resample over. Declared, the same value as every other table here."
        ),
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    opt = options()
    sampler = read_rows(opt.sampler_trace)
    geometric = read_rows(opt.geometric_trace)

    if len(sampler) != len(geometric):
        raise ValueError(
            f"{opt.sampler_trace} holds {len(sampler)} cycles and {opt.geometric_trace} holds "
            f"{len(geometric)} frames. ev71_production.py writes one frame and one sampler "
            "line per cycle, so a difference is a truncated file, not an offset to trim away."
        )
    for column in (opt.geometric_column, opt.geometric_change_column):
        if column not in geometric[0]:
            raise ValueError(f"{opt.geometric_trace} has no column {column!r}")

    # The resampling unit. Blocks are contiguous and equal-length, the trailing remainder going
    # to the last block, which is how trace_lib.block_length splits every other table here.
    per_block = len(sampler) // opt.blocks
    if per_block < 1:
        raise SystemExit(
            f"{len(sampler)} cycles cannot be split into {opt.blocks} blocks. That is a "
            "statement about the run, not a reason to use fewer blocks: report it."
        )

    rows = []
    disagreements = 0
    largest = 0
    for index, (s_row, g_row) in enumerate(zip(sampler, geometric)):
        if int(s_row["frame"]) != index or int(g_row["frame"]) != index:
            raise ValueError(
                f"row {index}: sampler frame {s_row['frame']}, geometric frame "
                f"{g_row['frame']}. Both files must number frames 0 upwards without gaps."
            )
        loch = int(s_row["n_sphere_loch"])
        geo = int(float(g_row[opt.geometric_column]))
        difference = geo - loch
        if difference:
            disagreements += 1
            largest = max(largest, abs(difference))
        rows.append(
            {
                "arm": opt.arm,
                "block": f"{opt.arm}_b{min(index // per_block, opt.blocks - 1):03d}",
                "frame": index,
                "cycle": int(s_row["cycle"]),
                "time_ps": s_row["time_ps"],
                "n_sphere_loch": loch,
                "n_sphere_geometric": geo,
                "difference_geometric_minus_loch": difference,
                "n_sphere_changes": g_row[opt.geometric_change_column],
                "n_gcmc_exchange": s_row["n_gcmc_exchange"],
            }
        )

    opt.out.parent.mkdir(parents=True, exist_ok=True)
    with opt.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    report = {
        "arm": opt.arm,
        "rows": len(rows),
        "sampler_trace": str(opt.sampler_trace.resolve()),
        "geometric_trace": str(opt.geometric_trace.resolve()),
        "frames_where_the_two_counts_differ": disagreements,
        "largest_absolute_difference": largest,
        "note": (
            "The verdict on whether these two counts are the same quantity is the known-answer "
            "claim in context.toml, adjudicated by claimcheck. These two numbers are reported "
            "and decide nothing here."
        ),
    }
    opt.report.parent.mkdir(parents=True, exist_ok=True)
    opt.report.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
