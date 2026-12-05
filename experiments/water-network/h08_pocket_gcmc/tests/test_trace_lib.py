#!/usr/bin/env python
"""Two-sided tests for the N(t) machinery, on synthetic traces with known answers.

    pytest /home/ben/code/projects/water-network/experiments/h08_pocket_gcmc/tests -q

Every test here has a known-good and a known-bad side, because a check that only ever passes
cannot fail and so establishes nothing. The known answers are:

  a plateau with noise          is equilibrated, and the discard point is early
  a trace still rising          is NOT, and the discard point is late or the drift is positive
  a water at the centre         is counted
  a water beyond the radius     is not
  a water one box away          is counted when the minimum image is applied, not otherwise
  a correlated trace            gives a WIDER interval over blocks than over frames
  a sphere drawn in bulk        holds the bulk expectation for its volume
  a constant trace              has no correlation time to estimate and says so
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import trace_lib as T


def plateau(n: int = 2000, level: float = 50.0, noise: float = 1.5, seed: int = 1) -> np.ndarray:
    """A stationary trace: the answer a converged pocket water count should give."""
    rng = np.random.default_rng(seed)
    return level + rng.normal(0.0, noise, size=n)


def filling(n: int = 2000, level: float = 50.0, tau: float = 400.0, seed: int = 2) -> np.ndarray:
    """A pocket still filling: an exponential approach that has not got there by the end."""
    rng = np.random.default_rng(seed)
    t = np.arange(n, dtype=np.float64)
    return level * (1.0 - np.exp(-t / tau)) + rng.normal(0.0, 1.0, size=n)


def correlated(n: int = 2000, rho: float = 0.97, seed: int = 3) -> np.ndarray:
    """An AR(1) trace: stationary, but with a long correlation time."""
    rng = np.random.default_rng(seed)
    out = np.zeros(n)
    for i in range(1, n):
        out[i] = rho * out[i - 1] + rng.normal(0.0, 1.0)
    return out + 50.0


# ------------------------------------------------------------------ equilibration detection


def test_a_plateau_is_equilibrated_early():
    found = T.equilibration_point(plateau())
    assert found.t_equil_frames < 0.2 * found.n_frames
    assert found.n_eff > 100


def test_a_filling_trace_is_not_equilibrated_early():
    """The known-bad side. A trace still rising must not be read as stationary from frame 0."""
    rising = T.equilibration_point(filling())
    flat = T.equilibration_point(plateau())
    assert rising.t_equil_frames > flat.t_equil_frames


def test_a_filling_trace_drifts_and_a_plateau_does_not():
    """The quantity the central claim is made on, checked on both known answers.

    The claim is a rank correlation between block index and block mean. On a filling trace it
    must be strongly positive; on a plateau it must be near zero. If these two were not
    separated, the claim could not tell an equilibrated pocket from a filling one.
    """
    from scipy.stats import spearmanr

    rising = T.block_means(filling(), 20)
    flat = T.block_means(plateau(), 20)
    index = np.arange(20)
    assert spearmanr(index, rising).statistic > 0.9
    assert abs(spearmanr(index, flat).statistic) < 0.6


def test_a_short_run_fails_where_the_same_trace_cut_long_passes():
    """The failing twin, as a property of the data and not of a threshold.

    The first 300 frames of a filling trace are almost all transient, so they drift. The same
    process run twenty times longer is dominated by its plateau. A short run therefore fails
    an equilibration claim that the long run passes, which is why the deliberately short arm
    is registered as an experiment and not assumed.
    """
    from scipy.stats import spearmanr

    long_trace = filling(n=20000, tau=400.0)
    short = T.block_means(long_trace[:300], 6)
    full = T.block_means(long_trace[T.equilibration_point(long_trace).t_equil_frames :], 20)
    assert spearmanr(np.arange(short.size), short).statistic > 0.8
    assert abs(spearmanr(np.arange(full.size), full).statistic) < 0.6


def test_a_constant_trace_reports_no_correlation_time():
    found = T.equilibration_point(np.full(500, 42.0))
    assert found.correlation_time_frames == 0.0
    assert found.t_equil_frames == 0


# ------------------------------------------------------------------------- pocket counting


def test_a_water_inside_is_counted_and_one_outside_is_not():
    centre = np.array([0.0, 0.0, 0.0])
    inside = np.array([[1.0, 1.0, 1.0]])
    outside = np.array([[20.0, 0.0, 0.0]])
    assert T.count_in_sphere(inside, centre, 10.0) == 1
    assert T.count_in_sphere(outside, centre, 10.0) == 0
    assert T.count_in_sphere(np.vstack([inside, outside]), centre, 10.0) == 1


def test_the_boundary_is_inclusive_and_just_beyond_it_is_not():
    centre = np.zeros(3)
    assert T.count_in_sphere(np.array([[10.0, 0.0, 0.0]]), centre, 10.0) == 1
    assert T.count_in_sphere(np.array([[10.001, 0.0, 0.0]]), centre, 10.0) == 0


def test_the_minimum_image_finds_a_water_across_the_boundary():
    """Without periodic imaging a water one box length away is missed, and nothing raises.

    This is the trap that gave 46.64 A where the answer was 0.65 A: the count is simply wrong
    and the run completes. The test asserts both sides, so a counter that silently drops the
    box cannot pass.
    """
    pytest.importorskip("MDAnalysis")
    box = np.array([30.0, 30.0, 30.0, 90.0, 90.0, 90.0])
    centre = np.array([1.0, 1.0, 1.0])
    wrapped = np.array([[29.0, 1.0, 1.0]])
    assert T.count_in_sphere(wrapped, centre, 5.0, box=box) == 1
    assert T.count_in_sphere(wrapped, centre, 5.0, box=None) == 0


def test_a_sphere_in_bulk_holds_the_bulk_expectation():
    """The known answer for the geometry: a uniform box at bulk density, counted in a sphere.

    Any error in the volume, the radius or the units moves this away from the expectation by
    far more than the sampling spread of a few thousand draws.
    """
    rng = np.random.default_rng(7)
    radius = 10.0
    edge = 60.0
    density = T.BULK_WATER_NUMBER_DENSITY_A3
    n_waters = int(round(density * edge**3))
    positions = rng.uniform(0.0, edge, size=(n_waters, 3))
    centre = np.full(3, edge / 2.0)
    counted = T.count_in_sphere(positions, centre, radius)
    expected = T.bulk_expectation(radius, density)
    assert abs(counted - expected) < 4.0 * np.sqrt(expected)


def test_the_bulk_expectation_is_the_volume_times_the_density():
    assert T.bulk_expectation(10.0, 0.0334) == pytest.approx(139.906, rel=1e-4)
    assert T.sphere_volume(10.0) == pytest.approx(4188.79, rel=1e-4)


# ------------------------------------------------------------------- blocks, not frames


def test_blocks_give_a_wider_interval_than_frames_on_a_correlated_trace():
    """The whole reason the resampling unit is the block.

    Resampling frames of an AR(1) trace treats correlated samples as independent and returns
    an interval that is too narrow. The known-good side is the correlated trace, where blocks
    must be wider; the known-bad side is independent noise, where the two agree to within a
    small factor because there is no correlation for blocks to recover.
    """
    tight = T.blocks_wider_than_frames(correlated(), 20)
    assert tight["ratio"] > 2.0
    independent = T.blocks_wider_than_frames(plateau(n=2000, noise=1.0), 20)
    assert independent["ratio"] < 2.0


def test_block_means_drop_the_remainder_from_the_end_and_keep_blocks_equal():
    means = T.block_means(np.arange(103, dtype=float), 10)
    assert means.size == 10
    assert T.block_length(103, 10) == 10
    assert means[0] == pytest.approx(4.5)


def test_too_few_blocks_or_frames_is_refused():
    with pytest.raises(ValueError):
        T.block_means(np.arange(100, dtype=float), 1)
    with pytest.raises(ValueError):
        T.block_means(np.arange(5, dtype=float), 10)


def test_lag_pairs_measure_the_change_over_half_the_run():
    rising = np.arange(20, dtype=float)
    deltas = T.lag_pairs(rising)
    assert deltas.size == 10
    assert np.allclose(deltas, 10.0)
    flat = T.lag_pairs(np.full(20, 7.0))
    assert np.allclose(flat, 0.0)


def test_lag_pairs_refuse_too_few_blocks():
    with pytest.raises(ValueError):
        T.lag_pairs(np.array([1.0, 2.0]))


# ------------------------------------------------------------------------- ghost histories


def test_ghost_records_give_the_active_count_per_frame():
    text = "1,2,3\n1,2\n\n4\n"
    records = T.ghost_records(text)
    assert [len(record) for record in records] == [3, 2, 0, 1]
    assert T.active_ghosts(records, 45) == [42, 43, 45, 44]


def test_a_malformed_or_overfull_ghost_file_is_refused():
    with pytest.raises(ValueError):
        T.ghost_records("1,2,x\n")
    with pytest.raises(ValueError):
        T.ghost_records("1,1\n")
    with pytest.raises(ValueError):
        T.active_ghosts([[1, 2, 3]], 2)
