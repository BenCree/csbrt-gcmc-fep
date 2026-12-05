#!/usr/bin/env python3
"""Acceptance check for seeded EV-A71 FEP runs. Reads what the runs wrote.

A run (one edge, one replicate) is accepted only when ALL of these hold, each
read from the run's own files, never from a file count:

  receipt   receipt.json exists, names a run seed >= 1, a frame selection rule,
            the density-series replicate and the frame's sha256, records
            fep_gcmc = 0 and the pinned config digest
  frame     setup/fep_preparation.complete.json records
            bound_input_coordinates_sha256 equal to the receipt's frame digest
  legs      bound/ and free/fep_leg.complete.json are `completed`, record
            signature.gcmc false, signature.config_sha256 equal to the pin and
            signature.seed equal to the receipt's run seed
  seeds     each leg's seed_ledger.jsonl has no context whose read-back seed
            differs from the one set, and a non-zero read-back integrator seed
            at >= 11 distinct lambda values
  result    analysis.json is `completed` with a finite ddG

Across the replicates of one edge that are present: distinct run seeds and
distinct frame digests. Exit 0 only if every named run passes.

Usage (on thira):
  python3 check_seeded_run.py --root /work/ben/ev71_seeded_replicates --tasks 0,1,2
  python3 check_seeded_run.py --root /work/ben/ev71_seeded_replicates --all
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

CONFIG_SHA = "c343872cd79df10bf25a4b1551c2618011f76777247b62bdfcde2cf14443360e"
EXPECTED_WINDOWS = 11


def load(path: Path) -> dict | None:
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def check_ledger(path: Path, expected_windows: int) -> list[str]:
    if not path.is_file():
        return [f"no seed ledger {path}"]
    problems, seeded = [], set()
    for number, line in enumerate(path.read_text().splitlines(), start=1):
        if not line.strip():
            continue
        try:
            row = json.loads(line)
        except ValueError:
            problems.append(f"{path.name}:{number} is not JSON")
            continue
        if row.get("event") != "context":
            continue
        if not row.get("match"):
            problems.append(f"{path.name}:{number} seed read back differs from the seed set")
        if row.get("readback", {}).get("integrator", 0):
            seeded.add(row.get("lambda"))
    if len(seeded) < expected_windows:
        problems.append(f"{path.name}: seeded integrator at {len(seeded)} lambda values, "
                        f"{expected_windows} expected")
    return problems


def ddg(analysis: dict) -> float | None:
    try:
        value = analysis["relative_binding_free_energy"][0]
        number = float(str(value).split()[0])
    except (KeyError, IndexError, TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def check_run(run_dir: Path, config_sha: str = CONFIG_SHA,
              expected_windows: int = EXPECTED_WINDOWS) -> tuple[list[str], dict]:
    problems: list[str] = []
    receipt = load(run_dir / "receipt.json")
    if receipt is None:
        return [f"no readable receipt.json in {run_dir}"], {}
    seed = receipt.get("run_seed")
    if not isinstance(seed, int) or seed < 1:
        problems.append("receipt has no run seed >= 1")
    for key in ("frame_rule", "frame_density_rep", "bound_rst7_sha256"):
        if not receipt.get(key):
            problems.append(f"receipt lacks {key}")
    if receipt.get("fep_gcmc") != 0:
        problems.append(f"receipt fep_gcmc is {receipt.get('fep_gcmc')}, not 0")
    if receipt.get("config_sha256") != config_sha:
        problems.append("receipt config digest is not the pin")

    prep = load(run_dir / "setup" / "fep_preparation.complete.json")
    if prep is None:
        problems.append("no fep_preparation.complete.json")
    elif prep.get("signature", {}).get("bound_input_coordinates_sha256") != receipt.get(
            "bound_rst7_sha256"):
        problems.append("preparation consumed a bound frame other than the receipt's")

    for leg in ("bound", "free"):
        marker = load(run_dir / leg / "fep_leg.complete.json")
        if marker is None:
            problems.append(f"no {leg}/fep_leg.complete.json")
            continue
        sig = marker.get("signature", {})
        if marker.get("status") != "completed":
            problems.append(f"{leg} leg not completed")
        if sig.get("gcmc") is not False:
            problems.append(f"{leg} signature.gcmc is {sig.get('gcmc')}, not false")
        if sig.get("config_sha256") != config_sha:
            problems.append(f"{leg} config digest is not the pin")
        if sig.get("seed") != seed:
            problems.append(f"{leg} signature.seed {sig.get('seed')} != receipt {seed}")
        problems.extend(f"{leg}: {p}" for p in
                        check_ledger(run_dir / leg / "seed_ledger.jsonl", expected_windows))

    analysis = load(run_dir / "analysis.json")
    value = None if analysis is None else ddg(analysis)
    if analysis is None or analysis.get("status") != "completed":
        problems.append("no completed analysis.json")
    elif value is None:
        problems.append("analysis.json has no finite ddG")
    return problems, {"seed": seed, "frame": receipt.get("bound_rst7_sha256"), "ddg": value}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--tasks", help="comma-separated task ids from replicates.tsv")
    group.add_argument("--all", action="store_true")
    opt = parser.parse_args()

    with (opt.root / "manifests" / "replicates.tsv").open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not opt.all:
        wanted = {int(t) for t in opt.tasks.split(",") if t.strip()}
        rows = [r for r in rows if int(r["task"]) in wanted]
        if len(rows) != len(wanted):
            print(f"FAIL: {len(wanted) - len(rows)} requested task(s) not in replicates.tsv")
            return 1

    refused_runs, edge_refusals, by_edge = 0, 0, {}
    for row in rows:
        run_dir = opt.root / "runs" / f"rep{row['replicate']}" / row["edge_id"]
        problems, facts = check_run(run_dir)
        if problems:
            refused_runs += 1
            print(f"REFUSED task {row['task']} {row['edge_id']} rep{row['replicate']}:")
            for p in problems:
                print(f"    {p}")
        else:
            print(f"accepted task {row['task']} {row['edge_id']} rep{row['replicate']} "
                  f"seed {facts['seed']} ddG {facts['ddg']:+.4f} kcal/mol")
            by_edge.setdefault(row["edge_id"], []).append(facts)
    for edge, facts in by_edge.items():
        if len({f["seed"] for f in facts}) != len(facts):
            edge_refusals += 1
            print(f"REFUSED edge {edge}: replicates share a seed")
        if len({f["frame"] for f in facts}) != len(facts):
            edge_refusals += 1
            print(f"REFUSED edge {edge}: replicates share a bound frame")
    print(f"{len(rows) - refused_runs} of {len(rows)} runs accepted; "
          f"{edge_refusals} edge-level refusal(s)")
    return 0 if refused_runs == 0 and edge_refusals == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
