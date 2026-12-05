#!/usr/bin/env python
"""Water count against time, N(t), and the block statistics an equilibration claim needs.

Imported by every rule in this experiment. Nothing here is run directly and nothing here
prints a result: the rules that import it write tables, and `claimcheck.relate` decides the
verdicts.

WHAT ONE NUMBER MEANS
---------------------
N is a COUNT OF WATER MOLECULES, one integer per trajectory frame, and there are three
different N in this experiment. They are kept in separate columns because they answer
different questions and because two of them have been confused in this lab before:

  `n_sphere`  water oxygens whose position lies inside the GCMC sphere at that frame, with
              the minimum image applied and that frame's INACTIVE ghost residues excluded.
              This is "how many waters are in the pocket". It is the headline N.
  `n_sites`   how many of the discovered hydration sites are occupied at that frame, an
              integer from 0 to the number of sites. This is "how much of the water NETWORK
              is present". It is bounded by the site count and is not a count of pocket
              waters.
  `n_ghost`   how many of the sampler's ghost waters are switched on at that frame, read as
              `num_ghost_waters - len(record)` from the ghost file's line for that frame.
              This is the NET NUMBER INSERTED BY GCMC relative to the starting system, not a
              count of waters in any region. A sphere is a region of space, not a container:
              bulk water also enters and leaves it under molecular dynamics, so `n_ghost` and
              `n_sphere` are not the same quantity and neither is a substitute for the other.

WHY BLOCKS, AND NEVER FRAMES
----------------------------
Successive frames of a trajectory are correlated, so resampling frames gives an interval
that is far too narrow: it measures how many frames were written, not how much independent
sampling they hold. Every interval in this experiment resamples BLOCKS of consecutive
frames. `blocks_wider_than_frames` is the two-sided check that this is doing something, and
`tests/test_trace_lib.py` asserts it on a correlated series.

THE EQUILIBRATION RULE
----------------------
`equilibration_point` is Chodera's rule (JCTC 12:1799, 2016) through
`pymbar.timeseries.detect_equilibration`: for each candidate truncation t, count the
effectively uncorrelated samples remaining in [t, N), and take the t that maximises that
count. Discarding a fixed fraction does neither on purpose and can do either by accident.
The same call returns the statistical inefficiency g, from which the correlation time and
the effective sample size follow.

Not discarding the equilibration period reversed the sign of every autocorrelation-time
descriptor in this lab's MD work, because a decaying transient inflates the autocorrelation
function. The truncation is therefore applied before any mean is quoted, and the mean at
other truncations is reported beside it so the choice can be seen to matter or not.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, asdict

import numpy as np


#: Water molecules per cubic angstrom of bulk TIP3P at 300 K and 1 bar, as the Loch pipeline's
#: own density analysis declares it (`BULK_WATER_NUMBER_DENSITY_A3` in
#: /home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/scripts/ev71_density_sites.py,
#: recorded in every density-analysis JSON as `grid.bulk_water_number_density_per_angstrom3`).
#: Used only for the bulk known answer, never for a pocket count.
BULK_WATER_NUMBER_DENSITY_A3 = 0.0334


def sphere_volume(radius: float) -> float:
    """Volume of a sphere of this radius, in cubic angstroms."""
    if radius <= 0:
        raise ValueError("A sphere radius must be positive")
    return 4.0 / 3.0 * math.pi * radius**3


def bulk_expectation(radius: float, number_density: float = BULK_WATER_NUMBER_DENSITY_A3) -> float:
    """Waters expected in a sphere of this radius placed in bulk solvent.

    The known answer for the counting code. A sphere drawn in bulk water, away from protein
    and ligand, must hold this many waters on average; a counter that is broken in its
    geometry, its units or its periodic imaging does not land here by accident.
    """
    if number_density <= 0:
        raise ValueError("A number density must be positive")
    return sphere_volume(radius) * number_density


def count_in_sphere(
    positions: np.ndarray,
    centre: np.ndarray,
    radius: float,
    box: np.ndarray | None = None,
) -> int:
    """Water oxygens inside a sphere, with the minimum image applied.

    `positions` is (n, 3) in angstroms, one row per candidate water oxygen; rows belonging to
    inactive ghosts must already have been removed by the caller, because a parked ghost sits
    at an arbitrary position and a GCMC run keeps several of them.

    `box` is MDAnalysis's six-element [lx, ly, lz, alpha, beta, gamma] dimensions array. When
    it is given the separation is the exact minimum image, through
    `MDAnalysis.lib.distances.distance_array`, which handles a triclinic cell. The boxes in
    this lab's trajectories are triclinic and `round(delta / box) * box` LOOKS like a fix and
    is not: on one ligand it gave RMSF 46.64 A raw, 38.03 A under that orthorhombic
    correction and 0.65 A under the exact minimum image, and no wrong answer raised an
    exception. When `box` is None the separation is plain Euclidean, which is correct only for
    coordinates already made whole.
    """
    positions = np.asarray(positions, dtype=np.float64)
    if positions.size == 0:
        return 0
    if positions.ndim != 2 or positions.shape[1] != 3:
        raise ValueError("positions must be an (n, 3) array of coordinates")
    centre = np.asarray(centre, dtype=np.float64).reshape(1, 3)
    if radius <= 0:
        raise ValueError("A sphere radius must be positive")
    if box is None:
        separation = np.linalg.norm(positions - centre, axis=1)
    else:
        from MDAnalysis.lib.distances import distance_array

        separation = distance_array(
            centre.astype(np.float32), positions.astype(np.float32), box=np.asarray(box)
        )[0]
    return int(np.count_nonzero(separation <= radius))


def ghost_records(text: str) -> list[list[int]]:
    """Parse a Loch ghost file: one line per reported frame, the inactive ghost residues on it.

    The same parse as `read_ghost_records` in
    /home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/scripts/pipeline_utils.py,
    which that pipeline then reduces to a minimum, a maximum and a final value, discarding the
    per-frame trace. Keeping the trace is the point of this experiment, so it is parsed here
    rather than imported, and a blank line is a frame with no inactive ghost and not a
    missing frame.
    """
    records: list[list[int]] = []
    for number, line in enumerate(text.splitlines(), start=1):
        try:
            values = [int(value.strip()) for value in line.split(",") if value.strip()]
        except ValueError as error:
            raise ValueError(f"Invalid ghost index on ghost-file line {number}") from error
        if any(value < 0 for value in values):
            raise ValueError(f"Negative ghost index on ghost-file line {number}")
        if len(values) != len(set(values)):
            raise ValueError(f"Duplicate ghost index on ghost-file line {number}")
        records.append(values)
    return records


def active_ghosts(records: list[list[int]], num_ghost_waters: int) -> list[int]:
    """Ghost waters switched ON at each frame: the buffer size less the inactive ones."""
    counts = []
    for index, record in enumerate(records):
        if len(record) > num_ghost_waters:
            raise ValueError(
                f"Frame {index} reports {len(record)} inactive ghosts, more than the "
                f"{num_ghost_waters} the sampler was given"
            )
        counts.append(num_ghost_waters - len(record))
    return counts


# --------------------------------------------------------------------------- equilibration


@dataclass(frozen=True)
class Equilibration:
    """What the Chodera rule found in one trace, and what follows for the blocks."""

    n_frames: int
    t_equil_frames: int
    statistical_inefficiency: float
    correlation_time_frames: float
    n_eff: float
    n_production_frames: int

    def as_row(self) -> dict[str, object]:
        return asdict(self)


def equilibration_point(series: np.ndarray) -> Equilibration:
    """Discard point, correlation time and effective sample size for one trace.

    `pymbar.timeseries.detect_equilibration` returns (t, g, Neff_max): the truncation that
    maximises the number of uncorrelated samples, the statistical inefficiency g of the
    remainder, and that number of samples. The correlation time is (g - 1) / 2 in frames,
    which is the definition g = 1 + 2 * tau that pymbar's own documentation uses.

    A constant series has no autocorrelation to estimate. pymbar raises on it, so it is caught
    and reported as a correlation time of zero with every frame independent: a constant trace
    is a degenerate input and this function says so rather than failing the rule that called
    it. The claim on a constant trace is expected back `unverifiable` from `relate`, which is
    the control, and that verdict must come from the estimator and not from a special case
    here.
    """
    values = np.asarray(series, dtype=np.float64).ravel()
    n_frames = int(values.size)
    if n_frames < 2:
        raise ValueError("An equilibration point needs at least 2 frames")
    if np.ptp(values) == 0.0:
        return Equilibration(
            n_frames=n_frames,
            t_equil_frames=0,
            statistical_inefficiency=1.0,
            correlation_time_frames=0.0,
            n_eff=float(n_frames),
            n_production_frames=n_frames,
        )
    from pymbar.timeseries import detect_equilibration

    t_equil, inefficiency, n_eff = detect_equilibration(values)
    inefficiency = float(inefficiency)
    return Equilibration(
        n_frames=n_frames,
        t_equil_frames=int(t_equil),
        statistical_inefficiency=inefficiency,
        correlation_time_frames=max(0.0, (inefficiency - 1.0) / 2.0),
        n_eff=float(n_eff),
        n_production_frames=n_frames - int(t_equil),
    )


# ---------------------------------------------------------------------------------- blocks


def block_means(series: np.ndarray, n_blocks: int) -> np.ndarray:
    """Mean of each of `n_blocks` contiguous, equal-length blocks.

    Frames left over when the length does not divide are dropped from the END, so every block
    holds the same number of frames and no block carries more weight than another. The count
    dropped is reported by the caller, never silently.
    """
    values = np.asarray(series, dtype=np.float64).ravel()
    if n_blocks < 2:
        raise ValueError("Blocks are the resampling unit, so there must be at least 2")
    if values.size < n_blocks:
        raise ValueError(f"{values.size} frames cannot be split into {n_blocks} blocks")
    per_block = values.size // n_blocks
    kept = values[: per_block * n_blocks]
    return kept.reshape(n_blocks, per_block).mean(axis=1)


def block_length(n_frames: int, n_blocks: int) -> int:
    """Frames in each block, by the same floor division `block_means` uses."""
    if n_blocks < 2:
        raise ValueError("Blocks are the resampling unit, so there must be at least 2")
    return int(n_frames // n_blocks)


def lag_pairs(means: np.ndarray) -> np.ndarray:
    """The change in the block mean over half the production period, once per starting block.

    "Before and after" inside one production run, as a column a value claim can be made on.
    Block i is paired with block i + B/2, so each row is the same quantity measured twice,
    separated by half the run, and the resampling unit is the PAIR. An odd number of blocks
    drops the middle one, which belongs to neither half.

    Pairing at a fixed lag rather than pooling the two halves is deliberate: a pooled
    difference of two means is one number with no unit to resample, and the spread across
    starting points is what says whether the difference is larger than the run's own
    wandering.
    """
    means = np.asarray(means, dtype=np.float64).ravel()
    half = means.size // 2
    if half < 2:
        raise ValueError("A lag-paired difference needs at least 4 blocks")
    return means[means.size - half :] - means[:half]


def blocks_wider_than_frames(series: np.ndarray, n_blocks: int, seed: int = 0) -> dict[str, float]:
    """95% interval width of the mean, resampling blocks against resampling frames.

    The reason blocks are the resampling unit, as a number rather than an assertion. On a
    correlated trace the block interval must be the wider of the two; if it is not, either the
    trace holds no correlation or the blocks are too short to carry it.
    """
    values = np.asarray(series, dtype=np.float64).ravel()
    means = block_means(values, n_blocks)
    rng = np.random.default_rng(seed)
    draws = 2000

    def width(population: np.ndarray) -> float:
        size = population.size
        samples = population[rng.integers(0, size, size=(draws, size))].mean(axis=1)
        low, high = np.percentile(samples, [2.5, 97.5])
        return float(high - low)

    block_width = width(means)
    frame_width = width(values)
    return {
        "block_interval_width": block_width,
        "frame_interval_width": frame_width,
        "ratio": block_width / frame_width if frame_width > 0 else math.inf,
    }
