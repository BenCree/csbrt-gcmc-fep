#!/usr/bin/env python
"""N(t) for the EV-A71 2A pocket, from a per-frame site array the campaign already wrote.

    python ev71_site_trace.py --series <dir with *-frame-site-series.npz> \
        --metrics <*-site-metrics.csv> --analysis <*-density-analysis.json> \
        --label ev71_x7259a --ps-per-frame 4.0 \
        --trace data/trace_ev71_x7259a.csv --known data/known_answer_ev71.csv

WHY THIS ARM EXISTS, AND WHAT IT IS FOR
---------------------------------------
The owner asked for the pocket water count against time on H08. This arm answers the same
question on the system the free-energy campaign actually ran, from files already on disk, at
no GPU cost. It is here for two reasons.

First, it is the only arm that can speak to the frames that campaign used.
/home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter established that every
bound leg of the twelve-arm EV-A71 FEP campaign is seeded from a Loch GCMC production frame,
and nothing has ever shown those production runs to be equilibrated. An H08 trace cannot
show it: only the EV-A71 runs' own traces can.

Second, it is a control on the machinery. The same block statistics, the same Chodera
truncation and the same claim forms run here on a 2,500-frame trace from a finished
production run, so a failure on the H08 arm can be told apart from a failure in this code.

WHAT WAS ALREADY COMPUTED AND THROWN AWAY, WHICH IS WHY THIS IS NOT A REPEAT
---------------------------------------------------------------------------
/home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/scripts/ev71_density_sites.py
computes `sphere_counts`, the number of physical waters in the GCMC sphere AT EVERY FRAME,
and then writes only three numbers from it (lines 749 to 753):

    "sphere_water_count": {"minimum": ..., "mean": ..., "maximum": ...}

The per-frame array is never saved, in that run or in any of the 192 runs of the density
series. For x7259a those three numbers are 41, 53.4728 and 66 over 2,500 frames. A minimum, a
mean and a maximum cannot say whether the count was rising, and that is exactly the question.

What IS saved per frame is `occupied` in the `-frame-site-series.npz`: a boolean array of
frames by discovered hydration sites. Summing it along the site axis gives a water count per
frame, so an N(t) trace is recoverable from the published files after all. It is a DIFFERENT N
from the discarded one and the difference is stated in every output:

    n_sites    how many of the discovered hydration sites hold a water at that frame, an
               integer from 0 to the number of sites. The water NETWORK, bounded by the site
               count.
    n_sphere   how many waters are in the sphere at that frame. NOT RECOVERABLE for this arm,
               because the array was discarded. Reported as absent, never imputed.

So this arm measures the equilibration of the site network, and the H08 arm measures both.
Writing `n_sites` into a column called `n_waters` would make the two look like one quantity,
which is how a column name becomes a claim, so it is not done.

THE KNOWN ANSWER
----------------
The site occupancy published in `-site-metrics.csv` must be reproducible by averaging
`occupied` over frames, because that is its definition. The release README asserts that
"every common-site output reconstructs exactly from its per-frame occupancy arrays"; this
turns the assertion into a claim that `relate` adjudicates. Without it, a wrong axis, a
transposed array or a site-order mismatch would show up as an honest null in everything else.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

import trace_lib as T


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--series", type=Path, required=True, help="Directory holding the run's outputs")
    parser.add_argument("--label", required=True, help="Arm label written into every row")
    parser.add_argument(
        "--ps-per-frame",
        type=float,
        required=True,
        help="Picoseconds of molecular dynamics between reported frames, from the protocol",
    )
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--known", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    return parser.parse_args()


def one(series: Path, pattern: str) -> Path:
    """The single file matching this pattern, or a refusal naming what was found.

    A glob rather than a built filename, because the release names its files after the ligand
    and this script must work on a run it has never seen. Several matches is a defect and not
    a thing to take the first of.
    """
    found = sorted(series.glob(pattern))
    if len(found) != 1:
        raise SystemExit(
            f"Expected exactly one {pattern} in {series}, found {len(found)}: "
            + ", ".join(path.name for path in found)
        )
    return found[0]


def main() -> None:
    opt = parse_args()
    series = opt.series.resolve()
    frame_npz = one(series, "*-frame-site-series.npz")
    metrics_csv = one(series, "*-site-metrics.csv")
    analysis_json = one(series, "*-density-analysis.json")

    with np.load(frame_npz, allow_pickle=False) as handle:
        site_ids = [str(value) for value in handle["site_ids"]]
        occupied = np.asarray(handle["occupied"])
        assigned = np.asarray(handle["assigned_water_residue"])

    # The array is (frames, sites): `ev71_density_sites.py` keeps a site on
    # `occupied.mean(axis=0) >= minimum_site_occupancy`, so axis 0 is frames. That is checked
    # here against the site count rather than assumed, because a transposed array would give a
    # trace of the wrong length and raise nothing.
    if occupied.ndim != 2:
        raise SystemExit(f"{frame_npz} holds a {occupied.ndim}-dimensional occupancy array")
    if occupied.shape[1] != len(site_ids):
        raise SystemExit(
            f"{frame_npz} has {occupied.shape[1]} columns against {len(site_ids)} site ids; "
            "the occupancy array is not (frames, sites)"
        )
    n_frames, n_sites = occupied.shape
    occupied = occupied.astype(bool)

    analysis = json.loads(analysis_json.read_text())
    declared_frames = int(analysis["trajectory_frames"])
    if declared_frames != n_frames:
        raise SystemExit(
            f"{analysis_json.name} declares {declared_frames} frames and the occupancy array "
            f"has {n_frames}"
        )

    n_sites_per_frame = occupied.sum(axis=1).astype(int)

    # Turnover, per frame so that it survives the equilibration truncation unchanged. For each
    # site, whether the water assigned to it differs from the water assigned at the previous
    # frame; summed over sites this is how many site occupancies CHANGED at that frame. A
    # vacancy is one of the states, so a site emptying or filling counts as a change.
    #
    # This column is the companion the central claim cannot do without. A water count that is
    # flat because the pocket has equilibrated and one that is flat because nothing is being
    # exchanged are the same trace, and
    # /home/ben/code/projects/water-network/gcmc-miel/gcmc_sampler_acceptance/context.toml
    # records the half-to-half drift criterion as FALSIFIED for exactly that reason: across
    # 489 receptors that campaign accepted a median of 13 water exchanges in 35,000 attempts,
    # a rate of 0.00037, and a frozen population passes any stationarity test ever written.
    changes = np.zeros(n_frames, dtype=int)
    if n_frames > 1:
        changes[1:] = (assigned[1:] != assigned[:-1]).sum(axis=1)

    # A STRICTER TURNOVER COLUMN, added 2026-11-16 because the one above cannot do the job it
    # was registered for. `n_site_changes` counts a site emptying or refilling, so a FIXED set
    # of waters jittering in and out across the site assignment radius scores on it exactly as
    # a genuinely exchanging population does. That is the same failure the claim was meant to
    # catch, one level down.
    #
    # `n_site_identity_swaps` counts only the sites where BOTH frames are occupied AND the water
    # occupying the site has changed, so a molecule has actually been replaced by a different
    # molecule. Jitter across the radius cannot produce it; a frozen population cannot produce
    # it. It is still not the accepted-move count, so it does not separate exchange by
    # grand-canonical insertion from exchange by diffusion, which is what the Monte Carlo
    # checklist's mc-05 asks for and what the H08 arm's sampler counters would supply.
    swaps = np.zeros(n_frames, dtype=int)
    if n_frames > 1:
        both_occupied = occupied[1:] & occupied[:-1]
        swaps[1:] = (both_occupied & (assigned[1:] != assigned[:-1])).sum(axis=1)

    with opt.trace.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "arm",
                "frame",
                "time_ps",
                "n_sites",
                "n_sites_total",
                "n_occupied_distinct",
                "n_site_changes",
                "n_site_identity_swaps",
            ]
        )
        for frame in range(n_frames):
            distinct = len({int(value) for value in assigned[frame] if int(value) >= 0})
            writer.writerow(
                [
                    opt.label,
                    frame,
                    f"{frame * opt.ps_per_frame:.4f}",
                    int(n_sites_per_frame[frame]),
                    n_sites,
                    distinct,
                    int(changes[frame]),
                    int(swaps[frame]),
                ]
            )

    # The known answer: the published per-site occupancy against the same quantity recomputed
    # from the per-frame array. Same number two ways, so a broken join cannot look like a null.
    published: dict[str, float] = {}
    with metrics_csv.open(newline="") as handle:
        for row in csv.DictReader(handle):
            published[row["site_id"] if "site_id" in row else row[list(row)[0]]] = float(
                row["occupancy"]
            )
    recomputed = occupied.mean(axis=0)
    with opt.known.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["arm", "site", "site_id", "occupancy_published", "occupancy_recomputed", "absolute_difference"]
        )
        for index, site_id in enumerate(site_ids):
            if site_id not in published:
                raise SystemExit(f"Site {site_id} of the array is absent from {metrics_csv.name}")
            difference = abs(published[site_id] - float(recomputed[index]))
            writer.writerow(
                [
                    opt.label,
                    site_id,
                    site_id,
                    f"{published[site_id]:.10f}",
                    f"{float(recomputed[index]):.10f}",
                    f"{difference:.12f}",
                ]
            )

    # What the discarded array would have told us, as far as the published summary allows: the
    # three numbers it was reduced to, carried forward so the report can quote them with their
    # source rather than from memory.
    sphere = analysis.get("sphere_water_count", {})
    equilibration = T.equilibration_point(n_sites_per_frame.astype(float))
    opt.summary.write_text(
        json.dumps(
            {
                "arm": opt.label,
                "frame_site_series": str(frame_npz),
                "site_metrics": str(metrics_csv),
                "density_analysis": str(analysis_json),
                "n_frames": n_frames,
                "n_sites_discovered": n_sites,
                "ps_per_frame": opt.ps_per_frame,
                "n_sites_mean": float(n_sites_per_frame.mean()),
                "sphere_water_count_as_published": sphere,
                "sphere_water_count_per_frame": "DISCARDED BY ev71_density_sites.py; not recoverable",
                "bulk_number_density_declared": analysis.get("grid", {}).get(
                    "bulk_water_number_density_per_angstrom3"
                ),
                "equilibration": equilibration.as_row(),
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
