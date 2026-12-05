"""The failing twin must be able to return a negative, and these tests are how that is checked.

A test that passes everything establishes nothing, and a failing twin that is flat by
construction is the same defect wearing a control's clothes. Three ways this one could have
been flat were found before any data existed; two are settled in the protocol and the third is
settled here, in code, with a two-sided fixture:

  - 10,000 of the 110,000 UVT1 attempts precede the first report  -> `--initial-attempts 0`
  - UVT1 writes no trajectory to count waters in                  -> the sampler's own report
  - the equilibration discard deletes the rise being claimed      -> `--no-truncate`, below

The third is the one a test can hold. A synthetic ramp must come back strongly positive and a
synthetic plateau must come back near zero, THROUGH THE SAME COMMAND THE RULE RUNS. Without
`--no-truncate` the ramp is indistinguishable from the plateau, which is asserted here too, so
the flag is shown to be the thing doing the work rather than assumed to be.
"""

from __future__ import annotations

import csv
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
BLOCKS = HERE.parent / "scripts" / "blocks_from_trace.py"


def write_trace(path: Path, counts) -> Path:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["arm", "frame", "time_ps", "n_sphere_loch", "n_gcmc_exchange"])
        for index, count in enumerate(counts):
            writer.writerow(["twin", index, f"{index * 0.01:.4f}", count, 1])
    return path


def block_means(trace: Path, tmp_path: Path, *, no_truncate: bool, tag: str):
    blocks_out = tmp_path / f"blocks_{tag}.csv"
    command = [
        sys.executable, "-I", str(BLOCKS),
        "--trace", str(trace), "--arm", "twin",
        "--count-column", "n_sphere_loch",
        "--change-column", "n_gcmc_exchange", "--change-name", "gcmc_exchange_rate",
        "--blocks", "20", "--seed", "1",
        "--blocks-out", str(blocks_out),
        "--halves-out", str(tmp_path / f"halves_{tag}.csv"),
        "--equilibration-out", str(tmp_path / f"equil_{tag}.csv"),
    ]
    if no_truncate:
        command.append("--no-truncate")
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    rows = list(csv.DictReader(blocks_out.open()))
    return (
        np.array([int(r["block_index"]) for r in rows]),
        np.array([float(r["n_mean"]) for r in rows]),
    )


def filling_pocket(n=110, plateau_at=40, final=52.0, seed=0):
    """A pocket that fills over the first `plateau_at` cycles and then holds, with noise."""
    rng = np.random.default_rng(seed)
    ramp = np.minimum(np.arange(n) / plateau_at, 1.0) * final
    return np.round(ramp + rng.normal(0.0, 0.8, n)).astype(int)


def already_full(n=110, level=52.0, seed=1):
    rng = np.random.default_rng(seed)
    return np.round(np.full(n, level) + rng.normal(0.0, 0.8, n)).astype(int)


def test_the_twin_detects_a_pocket_that_fills_the_whole_way_through(tmp_path):
    """Known good, the easy case: a monotone fill must come back at essentially 1.0."""
    trace = write_trace(tmp_path / "monotone.csv", filling_pocket(plateau_at=109))
    index, means = block_means(trace, tmp_path, no_truncate=True, tag="monotone")
    rho = stats.spearmanr(index, means).statistic
    assert rho > 0.95, f"a monotone fill gave rho = {rho:.3f}; the twin cannot see a rise"


def test_the_twin_detects_a_fill_that_plateaus_but_reports_it_weaker(tmp_path):
    """Known good, the realistic case, and a property of the design worth stating.

    A pocket that fills over the first third of the stage and then holds does NOT give a rank
    correlation near 1.0 over 20 blocks: 12 of the 20 blocks sit on the plateau and their
    order is noise, so the measured value is about 0.72. That is well inside H4b's registered
    range of 0.3 to 1.0 and it is why the range starts at 0.3 rather than at 0.9. Pinning the
    number here keeps that from being rediscovered as a disappointment when the data arrive.
    """
    trace = write_trace(tmp_path / "ramp.csv", filling_pocket(plateau_at=40))
    index, means = block_means(trace, tmp_path, no_truncate=True, tag="ramp")
    rho = stats.spearmanr(index, means).statistic
    assert 0.6 < rho < 0.9, f"a fill-then-plateau gave rho = {rho:.3f}, outside the expected band"


def test_the_twin_returns_flat_on_a_pocket_that_was_already_full(tmp_path):
    """Known bad: the twin must be CAPABLE of coming back flat, or it certifies nothing.

    This is the outcome H4b's evidence text says would mean either that the preparation does
    the work and the GCMC stage is not needed, or that the sampler is not inserting.
    """
    trace = write_trace(tmp_path / "flat.csv", already_full())
    index, means = block_means(trace, tmp_path, no_truncate=True, tag="flat")
    rho = stats.spearmanr(index, means).statistic
    assert abs(rho) < 0.5, f"an already-full pocket gave rho = {rho:.3f}, which is not flat"


def test_without_no_truncate_the_fill_is_discarded_and_the_twin_goes_flat(tmp_path):
    """The flag is shown to be load-carrying, not assumed to be.

    Chodera's rule finds the end of the rise and the default discard deletes it. If this test
    ever fails because the truncated ramp still reads as a rise, the discard has changed and
    the reason `--no-truncate` exists has to be re-established rather than quietly kept.
    """
    trace = write_trace(tmp_path / "ramp2.csv", filling_pocket(plateau_at=40))
    index_kept, means_kept = block_means(trace, tmp_path, no_truncate=True, tag="kept")
    index_cut, means_cut = block_means(trace, tmp_path, no_truncate=False, tag="cut")
    rho_kept = stats.spearmanr(index_kept, means_kept).statistic
    rho_cut = stats.spearmanr(index_cut, means_cut).statistic
    assert rho_kept > 0.6
    assert rho_cut < rho_kept - 0.2, (
        f"the discard removed nothing: rho was {rho_kept:.3f} whole and {rho_cut:.3f} "
        "truncated, so --no-truncate is not doing what the twin needs it to do"
    )


def test_the_discard_point_is_still_reported_when_it_is_not_applied(tmp_path):
    """Skipping the discard must not hide it: what would have been removed stays on the record."""
    trace = write_trace(tmp_path / "ramp3.csv", filling_pocket())
    block_means(trace, tmp_path, no_truncate=True, tag="rep")
    rows = list(csv.DictReader((tmp_path / "equil_rep.csv").open()))
    assert len(rows) == 1
    assert int(rows[0]["t_equil_frames"]) > 0, (
        "the equilibration table reports no discard point for a series that plainly has one"
    )
