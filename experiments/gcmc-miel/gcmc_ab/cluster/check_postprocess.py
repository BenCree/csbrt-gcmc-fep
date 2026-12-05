"""Acceptance check for the loch water-cluster array: reads every output.

A window passes only if its completion marker exists, its metrics JSON says 25
frames were read and at least one water was observed, and its cluster PDB has
at least one WAT record whose occupancy and B-factor columns are equal and lie
in (0, 1]. A file that exists but says something else fails, by name.

    python check_postprocess.py --tasks TASKS.csv [--rows 0,1]
"""
import argparse
import csv
import json
import sys
from pathlib import Path


def check_window(outdir: Path, prefix: str) -> str | None:
    marker = outdir / "postprocessing.complete.json"
    metrics = outdir / f"{prefix}-postprocess.json"
    clusters = outdir / f"{prefix}-lig-clusts.pdb"
    for p in (marker, metrics, clusters):
        if not p.is_file() or p.stat().st_size == 0:
            return f"missing {p.name}"
    m = json.loads(metrics.read_text())
    if m.get("trajectory_frames") != 25:
        return f"read {m.get('trajectory_frames')} frames, expected 25"
    if not m.get("water_observations"):
        return "no water observed within the sphere"
    n = 0
    for line in clusters.read_text().splitlines():
        if not line.startswith("ATOM") or line[17:20] != "WAT":
            continue
        occ, b = float(line[54:60]), float(line[60:66])
        if abs(occ - b) > 1e-6 or not 0 < b <= 1:
            return f"cluster {n + 1}: occupancy {occ} and B {b} disagree or out of range"
        n += 1
    if n == 0 or n != m.get("clusters"):
        return f"{n} WAT records against {m.get('clusters')} clusters in the metrics"
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tasks", type=Path, required=True)
    ap.add_argument("--rows", default=None, help="comma-separated task ids; default all")
    a = ap.parse_args()
    rows = list(csv.DictReader(a.tasks.open()))
    if a.rows:
        keep = set(a.rows.split(","))
        rows = [r for r in rows if r["task"] in keep]
    bad = quarantined = 0
    for r in rows:
        traj = Path(r["rundir"]) / f"traj_{r['lambda']}.dcd"
        if not traj.is_file():
            # An input that is absent is quarantined, not failed: the window
            # cannot be processed as written, and is named so it is not lost.
            # Two such windows were written in chunks (traj_<lambda>_000NN.dcd)
            # after a restart; joining them against the ghost records is a
            # decision about the data, not something to do silently here.
            chunks = sorted(Path(r["rundir"]).glob(f"traj_{r['lambda']}_*.dcd"))
            print(f"QUARANTINE {r['task']} {r['rep']} {r['edge']} lambda {r['lambda']}: "
                  f"no {traj.name}; {len(chunks)} chunk files instead")
            quarantined += 1
            continue
        why = check_window(Path(r["outdir"]), r["prefix"])
        if why:
            bad += 1
            print(f"FAIL {r['task']} {r['rep']} {r['edge']} lambda {r['lambda']}: {why}")
    print(f"{len(rows) - bad - quarantined} of {len(rows)} windows pass, {quarantined} quarantined, {bad} fail")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
