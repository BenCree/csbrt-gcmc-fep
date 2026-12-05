#!/usr/bin/env python
"""Turn one N(t) trace into the block tables every claim in this experiment is made on.

    python blocks_from_trace.py --trace data/trace_ev71_x7259a.csv --arm ev71_x7259a \
        --count-column n_sites --change-column n_site_changes --blocks 20 \
        --blocks-out data/blocks_ev71_x7259a.csv --halves-out data/halves_ev71_x7259a.csv \
        --equilibration-out data/equilibration_ev71_x7259a.csv \
        [--shuffled-out ...] [--constant-out ...]

One script for every arm, because an arm is an argument and not a copy of this file. The
equilibration truncation is applied first and everything downstream is computed on what
remains, so no mean in this experiment is quoted over frame 0 onwards.

WHAT ONE ROW OF EACH OUTPUT MEANS
---------------------------------
`blocks`         one contiguous block of production frames. `n_mean` is the mean water count
                 over that block's frames and `change_rate` the mean number of site
                 occupancies that changed per frame within it. The resampling unit of every
                 interval in this experiment is this row.
`halves`         one pair of blocks separated by half the production period: `half_delta` is
                 the later block's mean less the earlier one's, in waters. The owner's
                 "before and after" inside one run.
`equilibration`  one arm. The Chodera discard point, the correlation time, the effective
                 sample size, the block length against the correlation time, and the mean at
                 four truncations so the sensitivity to the choice is on the record.
`shuffled`       the RANDOM CONTROL. The same production frames in a random order, blocked the
                 same way. Shuffling destroys any trend while leaving the marginal
                 distribution alone, so the drift claim must come back agreeing with zero
                 here. If it does not, the design cannot resolve a trend and nothing else in
                 the experiment means anything.
`constant`       the DEGENERATE CONTROL. Every frame set to the production mean. A rank
                 correlation against a constant column is undefined, so `relate` must return
                 `unverifiable`. If it returns a verdict instead, a broken estimator and an
                 honest null look the same everywhere else.

WHY THE BLOCK COUNT IS FIXED BEFORE THE DATA AND NOT TUNED TO THE CORRELATION TIME
---------------------------------------------------------------------------------
A block count chosen after seeing the correlation time is a threshold fitted to the answer.
It is declared in `context.toml` and passed in here, and the block length against the
correlation time is REPORTED as a diagnostic row rather than enforced: if the blocks turn out
shorter than the correlation time, the interval is too narrow and the report says so, which
is a finding about the run and not a reason to change the unit afterwards.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import trace_lib as T


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--arm", required=True)
    parser.add_argument("--count-column", required=True, help="The N column this arm's claims are about")
    parser.add_argument("--change-column", default=None, help="Per-frame turnover column, where the arm has one")
    parser.add_argument(
        "--swap-column",
        default=None,
        help="Per-frame STRICT turnover column: one water replaced by a different water, "
        "which jitter across a site boundary cannot produce",
    )
    parser.add_argument("--blocks", type=int, required=True, help="Declared in context.toml, before the data")
    parser.add_argument("--seed", type=int, required=True, help="Recorded on every row; the shuffle uses it")
    parser.add_argument("--blocks-out", type=Path, required=True)
    parser.add_argument("--halves-out", type=Path, required=True)
    parser.add_argument("--equilibration-out", type=Path, required=True)
    parser.add_argument(
        "--no-truncate",
        action="store_true",
        help=(
            "Block the WHOLE series without discarding the equilibration period. For a failing "
            "twin of an equilibration stage only, where the rise is the quantity claimed and "
            "discarding it would make the claim flat by construction. The discard point is "
            "still computed and still reported."
        ),
    )
    parser.add_argument(
        "--change-name",
        default="change_rate",
        help="Header name for the --change-column rate. The claim names this column.",
    )
    parser.add_argument(
        "--swap-name",
        default="swap_rate",
        help="Header name for the --swap-column rate. The claim names this column.",
    )
    parser.add_argument("--shuffled-out", type=Path, default=None)
    parser.add_argument("--constant-out", type=Path, default=None)
    return parser.parse_args()


def read_column(path: Path, column: str) -> np.ndarray:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise SystemExit(f"No rows in {path}")
    if column not in rows[0]:
        raise SystemExit(f"{path} has no column {column}; it has {sorted(rows[0])}")
    values = []
    for number, row in enumerate(rows, start=2):
        text = row[column]
        try:
            values.append(float(text))
        except (TypeError, ValueError):
            raise SystemExit(f"Non-numeric {column} at {path}:{number}: {text!r}")
    return np.asarray(values, dtype=np.float64)


def write_blocks(
    path: Path,
    arm: str,
    means: np.ndarray,
    rates: np.ndarray | None,
    swaps: np.ndarray | None,
    per_block: int,
    seed: int,
    change_name: str = "change_rate",
    swap_name: str = "swap_rate",
) -> None:
    """Write one row per block.

    `change_name` and `swap_name` name the two rate columns in the header. They default to the
    names the EV-A71 arm's claims are registered against and exist because the H08 arms measure
    DIFFERENT rates in those two slots: `change_rate` there counts a hydration site emptying or
    refilling, while the H08 production table carries `gcmc_exchange_rate`, the accepted
    grand-canonical insertions and deletions, which is a different quantity and must not be
    read under a name that suggests otherwise. A column name is a claim, not evidence.
    """
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["arm", "block", "block_index", "n_mean", change_name, swap_name, "frames_in_block", "seed"]
        )
        for index, value in enumerate(means):
            rate = "" if rates is None else f"{rates[index]:.8f}"
            swap = "" if swaps is None else f"{swaps[index]:.8f}"
            writer.writerow(
                [arm, f"{arm}_b{index:03d}", index, f"{value:.8f}", rate, swap, per_block, seed]
            )


def main() -> None:
    opt = parse_args()
    counts = read_column(opt.trace, opt.count_column)
    changes = read_column(opt.trace, opt.change_column) if opt.change_column else None
    swaps = read_column(opt.trace, opt.swap_column) if opt.swap_column else None

    found = T.equilibration_point(counts)

    # THE DISCARD IS SKIPPED FOR A FAILING TWIN, AND THIS IS NOT AN OPTIMISATION.
    # Every production arm discards the equilibration period before any mean is quoted, because
    # not discarding it produced a signal that reversed sign in this lab. A failing twin of an
    # equilibration stage is the one series where that is exactly wrong: the claim on it is
    # that the water count RISES, and Chodera's rule finds the end of the rise and deletes it,
    # leaving the plateau. The twin would then read flat however hard the pocket filled, which
    # is the second way H4 was untestable and is the reason this flag exists. The discard point
    # is still computed and still written to the equilibration table, so what WOULD have been
    # removed is on the record either way.
    offset = 0 if opt.no_truncate else found.t_equil_frames
    production = counts[offset:]
    production_changes = None if changes is None else changes[offset:]
    production_swaps = None if swaps is None else swaps[offset:]

    if production.size < opt.blocks:
        raise SystemExit(
            f"{opt.arm}: {production.size} production frames after discarding "
            f"{found.t_equil_frames} cannot be split into {opt.blocks} blocks. This is a "
            "statement about the run, not a reason to use fewer blocks: report it."
        )

    means = T.block_means(production, opt.blocks)
    rates = None if production_changes is None else T.block_means(production_changes, opt.blocks)
    swap_rates = None if production_swaps is None else T.block_means(production_swaps, opt.blocks)
    per_block = T.block_length(production.size, opt.blocks)

    write_blocks(
        opt.blocks_out,
        opt.arm,
        means,
        rates,
        swap_rates,
        per_block,
        opt.seed,
        change_name=opt.change_name,
        swap_name=opt.swap_name,
    )

    deltas = T.lag_pairs(means)
    with opt.halves_out.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["arm", "pair", "pair_index", "half_delta", "seed"])
        for index, value in enumerate(deltas):
            writer.writerow([opt.arm, f"{opt.arm}_p{index:03d}", index, f"{value:.8f}", opt.seed])

    # Sensitivity to the truncation. Grossfield et al. (LiveCoMS 1(1):5067) check unc-14: a
    # mean that moves when another slice is discarded was not a mean of anything. Reported
    # beside the headline, never used to pick the truncation.
    def mean_from(start_fraction: float) -> float:
        start = int(round(start_fraction * counts.size))
        tail = counts[start:]
        return float(tail.mean()) if tail.size else float("nan")

    widths = T.blocks_wider_than_frames(production, opt.blocks, seed=opt.seed)
    with opt.equilibration_out.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "arm",
                "count_column",
                "n_frames",
                "t_equil_frames",
                "t_equil_fraction",
                "statistical_inefficiency",
                "correlation_time_frames",
                "n_eff",
                "n_production_frames",
                "n_blocks",
                "frames_in_block",
                "block_length_over_correlation_time",
                "mean_production",
                "mean_from_frame_0",
                "mean_from_25_percent",
                "mean_from_50_percent",
                "block_interval_width",
                "frame_interval_width",
                "block_over_frame_width",
                "seed",
            ]
        )
        tau = found.correlation_time_frames
        writer.writerow(
            [
                opt.arm,
                opt.count_column,
                found.n_frames,
                found.t_equil_frames,
                f"{found.t_equil_frames / found.n_frames:.6f}",
                f"{found.statistical_inefficiency:.6f}",
                f"{tau:.6f}",
                f"{found.n_eff:.6f}",
                found.n_production_frames,
                opt.blocks,
                per_block,
                f"{per_block / tau:.6f}" if tau > 0 else "inf",
                f"{production.mean():.6f}",
                f"{mean_from(0.0):.6f}",
                f"{mean_from(0.25):.6f}",
                f"{mean_from(0.50):.6f}",
                f"{widths['block_interval_width']:.6f}",
                f"{widths['frame_interval_width']:.6f}",
                f"{widths['ratio']:.6f}",
                opt.seed,
            ]
        )

    if opt.shuffled_out is not None:
        rng = np.random.default_rng(opt.seed)
        shuffled = production.copy()
        rng.shuffle(shuffled)
        write_blocks(
            opt.shuffled_out, f"{opt.arm}_shuffled", T.block_means(shuffled, opt.blocks), None, None, per_block, opt.seed
        )

    if opt.constant_out is not None:
        constant = np.full(production.size, float(production.mean()))
        write_blocks(
            opt.constant_out, f"{opt.arm}_constant", T.block_means(constant, opt.blocks), None, None, per_block, opt.seed
        )


if __name__ == "__main__":
    main()
