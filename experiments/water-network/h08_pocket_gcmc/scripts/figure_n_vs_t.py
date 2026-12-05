#!/usr/bin/env python
"""N against t: the water count frame by frame, with the equilibration discard point.

    python figure_n_vs_t.py --trace data/trace_ev71_x7259a.csv \
        --blocks data/blocks_ev71_x7259a.csv \
        --equilibration data/equilibration_ev71_x7259a.csv \
        --count-column n_sites --y-label 'Hydration sites occupied (count)' \
        --system 'EV-A71 2A protease with ligand x7259a' \
        --figure figures/n_vs_t.png --commentary figures/n_vs_t.commentary.md

ONE FIGURE, ONE POINT: has the pocket water count reached a stationary value?

Three things are drawn and nothing else. The per-frame count, which is the data. The block
means, which are the unit every interval resamples. The discard point, which is a reference
line a verdict depends on, so it stays on the canvas and is defined in the commentary.

NO WORDS ON THE CANVAS beyond the two axis labels with their units, the tick labels and the
key. No title, no caption, no annotation, no grid, no box frame, no minor ticks. What Nature
calls the figure legend this lab calls the caption, and it is written to the companion
`.commentary.md` rather than drawn inside the artwork: the page allowance is "Maximum page
dimensions are 180 mm wide by 170 mm tall (170 mm to fit a legend underneath)".

The figure is 183 mm wide (the double-column width) by 120 mm tall, 7 pt sans-serif text, every
line between 0.25 and 1 pt, 300 dpi.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

MM = 1.0 / 25.4
WIDTH_MM = 183.0
HEIGHT_MM = 120.0


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--blocks", type=Path, required=True)
    parser.add_argument("--equilibration", type=Path, required=True)
    parser.add_argument("--count-column", required=True)
    parser.add_argument("--y-label", required=True, help="Axis label with its unit in parentheses")
    parser.add_argument("--system", required=True, help="For the caption, not for the canvas")
    parser.add_argument("--figure", type=Path, required=True)
    parser.add_argument("--commentary", type=Path, required=True)
    parser.add_argument(
        "--note",
        action="append",
        default=[],
        help=(
            "A paragraph appended to the commentary, repeatable. For what the reader has to be "
            "told and the data cannot say: whose choice an arm was, and what it actually tests "
            "as opposed to what its name suggests."
        ),
    )
    parser.add_argument(
        "--caption",
        type=Path,
        default=None,
        help=(
            "Plain-prose caption, no headings and no markdown, for setting beneath the "
            "artwork in a talk or a paper. It is the first paragraph of the commentary and "
            "nothing else: the system, the cohort size, what one point is, what every colour "
            "and line mean, and what the error bars are or that there are none."
        ),
    )
    return parser.parse_args()


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def house_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 7,
            "axes.labelsize": 7,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7,
            "legend.fontsize": 7,
            "axes.linewidth": 0.5,
            "xtick.major.width": 0.5,
            "ytick.major.width": 0.5,
            "xtick.minor.visible": False,
            "ytick.minor.visible": False,
            "axes.grid": False,
            "legend.frameon": False,
            "figure.dpi": 300,
            "savefig.dpi": 300,
        }
    )


def main() -> None:
    opt = parse_args()
    house_style()

    trace = rows(opt.trace)
    if not trace:
        raise SystemExit(f"No rows in {opt.trace}")
    if opt.count_column not in trace[0]:
        raise SystemExit(f"{opt.trace} has no column {opt.count_column}")
    time_ps = np.array([float(row["time_ps"]) for row in trace])
    counts = np.array([float(row[opt.count_column]) for row in trace])

    block_rows = rows(opt.blocks)
    block_means = np.array([float(row["n_mean"]) for row in block_rows])

    diagnostics = rows(opt.equilibration)[0]
    t_equil_frames = int(diagnostics["t_equil_frames"])
    frames_in_block = int(diagnostics["frames_in_block"])
    ps_per_frame = time_ps[1] - time_ps[0] if time_ps.size > 1 else 1.0
    t_equil_ps = t_equil_frames * ps_per_frame

    # Each block mean is drawn at the centre of the span of time it averages over, which is
    # where it belongs: a block mean is not a value at an instant.
    block_centres = t_equil_ps + (np.arange(block_means.size) + 0.5) * frames_in_block * ps_per_frame

    figure, axes = plt.subplots(figsize=(WIDTH_MM * MM, HEIGHT_MM * MM))

    # The per-frame count is drawn as points and not as a joined line. N is an integer that
    # jumps between neighbouring values every few picoseconds, so joining the frames fills the
    # panel with vertical strokes that carry no information and hide the block means. The
    # points are the data and they stay; the line between them was never data.
    axes.plot(
        time_ps,
        counts,
        linestyle="none",
        marker="o",
        markersize=0.6,
        markeredgewidth=0.0,
        alpha=0.25,
        color="#5f6368",
        label="Count at one frame",
    )
    axes.plot(
        block_centres,
        block_means,
        marker="o",
        markersize=2.5,
        linewidth=0.8,
        color="#0072B2",
        label=f"Mean over one block of {frames_in_block} frames",
    )
    axes.axvline(
        t_equil_ps,
        linewidth=0.6,
        linestyle="--",
        color="#D55E00",
        label="Equilibration discard point",
    )

    axes.set_xlabel("Simulation time (ps)")
    axes.set_ylabel(opt.y_label)
    axes.spines["top"].set_visible(False)
    axes.spines["right"].set_visible(False)
    axes.legend(loc="best")
    figure.tight_layout()
    figure.savefig(opt.figure, bbox_inches="tight")
    plt.close(figure)

    production = counts[t_equil_frames:]

    if opt.caption is not None:
        # The caption a figure travels with. One paragraph, plain prose, no markdown and no
        # headings, naming the system, the cohort size, what one point is, what every mark on
        # the canvas means and what the error bars are. It says there are none rather than
        # leaving it to be inferred, because an undefined mark is decoration and an absent one
        # that goes unmentioned reads as an oversight.
        opt.caption.parent.mkdir(parents=True, exist_ok=True)
        opt.caption.write_text(
            f"The number of waters in the pocket against simulation time for {opt.system}, "
            f"over {len(trace)} frames at {ps_per_frame:g} ps per frame, "
            f"{len(trace) * ps_per_frame:g} ps in all. One grey point joined by a grey line is "
            f"the count at one frame, the quantity {opt.count_column}. One blue circle is the "
            f"mean over one block of {frames_in_block} consecutive frames, drawn at the centre "
            f"of the time span it averages; the block is the unit every interval in this "
            f"experiment resamples, because successive frames are correlated. The dashed "
            f"orange vertical line is the equilibration discard point at {t_equil_ps:g} ps "
            f"({t_equil_frames} frames, {t_equil_frames / len(trace):.1%} of the run), found by "
            f"Chodera's rule; everything to its left is discarded before any mean is quoted. "
            f"No error bars are drawn: the intervals are over blocks and belong to the claims, "
            f"which carry them. The mean over the production period is "
            f"{production.mean():.4f} waters and the run spans {counts.min():g} to "
            f"{counts.max():g}.\n"
        )

    opt.commentary.write_text(
        f"""# {opt.figure.name}

The number of waters in the pocket against simulation time, for {opt.system}.
{len(trace)} frames at {ps_per_frame:g} ps per frame, {len(trace) * ps_per_frame:g} ps in all.
One grey point joined by a grey line is the count at ONE FRAME. One blue circle is the mean over
ONE BLOCK of {frames_in_block} consecutive frames, drawn at the centre of the time span it
averages; blocks are the unit every interval in this experiment resamples, because successive
frames are correlated and resampling frames gives an interval that measures how often the
reporter fired rather than how much independent sampling the run holds. The dashed orange
vertical line is the equilibration discard point, at {t_equil_ps:g} ps
({t_equil_frames} frames, {t_equil_frames / len(trace):.1%} of the run): everything to its left
is discarded before any mean is quoted, and the blocks begin at it. NO ERROR BARS ARE DRAWN.
The intervals are over blocks and belong to the claims, which carry them in
`results/claims.json` and in their own claim figures under `figures/claims/`; drawing a bar on
each block mean would show the spread within a block, which is not the quantity any claim is
made on.

The quantity on the vertical axis is `{opt.count_column}`. It is a count of water molecules and
it is not interchangeable with the other counts this experiment reports: `n_sites` is how many
discovered hydration sites hold a water, bounded by the number of sites; `n_sphere` is how many
waters lie inside the GCMC sphere; `n_ghost` is how many of the sampler's ghost waters are
switched on, which is a net number inserted and not a count of waters in any region.

## What it shows

Mean over the production period: {production.mean():.4f} waters.
Range over the whole run: {counts.min():g} to {counts.max():g}.
Statistical inefficiency g = {float(diagnostics['statistical_inefficiency']):.4f}, so the
correlation time is {float(diagnostics['correlation_time_frames']):.4f} frames
({float(diagnostics['correlation_time_frames']) * ps_per_frame:.3f} ps) and the effective sample
size after the discard is {float(diagnostics['n_eff']):.2f} from
{diagnostics['n_production_frames']} frames. Each block is {frames_in_block} frames, which is
{diagnostics['block_length_over_correlation_time']} correlation times; a block shorter than the
correlation time would give an interval that is too narrow, and that ratio is reported rather
than enforced.

The 95% interval of the mean is {float(diagnostics['block_interval_width']):.4f} wide
resampling blocks against {float(diagnostics['frame_interval_width']):.4f} resampling frames, a
ratio of {float(diagnostics['block_over_frame_width']):.2f}. That ratio is the reason the
resampling unit is the block and not the frame.

Sensitivity to the discard point, which Grossfield et al. (LiveCoMS 1(1):5067) ask for as
unc-14: the mean is {float(diagnostics['mean_from_frame_0']):.4f} from frame 0,
{float(diagnostics['mean_production']):.4f} from the discard point,
{float(diagnostics['mean_from_25_percent']):.4f} from 25% and
{float(diagnostics['mean_from_50_percent']):.4f} from 50%. A mean that moves across those four
was not a mean of anything.

## What it does not show

Whether the waters are in the right places. This is a count and its stationarity; a pocket can
hold a stationary, well-exchanged count of waters in positions that are wrong.

Whether the count is flat because the pocket has equilibrated or because nothing is being
exchanged. Those two give the same figure. The turnover claim is what separates them, and it is
adjudicated beside this one rather than read off this canvas.
"""
    )

    if opt.note:
        with opt.commentary.open("a") as handle:
            handle.write("\n## Stated rather than inferred\n")
            for note in opt.note:
                handle.write("\n" + note.strip() + "\n")


if __name__ == "__main__":
    main()
