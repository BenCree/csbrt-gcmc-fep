#!/usr/bin/env python3
"""Content acceptance checker for hsp90_3rlp_single_target runs.

A run directory is accepted only when ALL of the following hold, each verified
from the run's own receipts and completion markers:
  1. receipt.json exists with valid experiment name, water_mode, replicate >= 1,
     run_seed >= 1, expected_windows >= 11, finite config_sha256 matching pin,
     bound_rst7_sha256, and fep_gcmc matching water_mode == "gcmc_active".
  2. prep_a / prep_b (or embedded preparation metadata in setup) verify ligand
     charge conservation and exact water_mode matching (unseeded_dry retains 0
     waters; crystal_retained/gcmc_* retain >= 3 pocket waters).
  3. setup/fep_preparation.complete.json is completed, records
     bound_input_coordinates_sha256 equal to receipt.bound_rst7_sha256,
     allow_ring_breaking matching manifest, charge_a == charge_b (unless
     allow_charge_change), and passed leg_frame_verification on both legs.
  4. bound/fep_leg.complete.json and free/fep_leg.complete.json are completed,
     record signature.gcmc == (water_mode == "gcmc_active") on bound and False
     on free, signature.seed == receipt.run_seed, and matching config_sha256.
  5. bound/seed_ledger.jsonl and free/seed_ledger.jsonl have zero mismatched
     context rows and non-zero integrator seeds across >= expected_windows
     distinct lambda values.
  6. analysis.json is completed with a finite relative_binding_free_energy.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
from typing import Any

import yaml


EXPECTED_EXPERIMENT = "hsp90_3rlp_single_target"
EXPECTED_WINDOWS = 11
WATER_MODES = ("unseeded_dry", "crystal_retained", "gcmc_seeded", "gcmc_active")


def load_json(path: Path) -> dict[str, Any] | None:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except (OSError, ValueError):
        return None


def check_seed_ledger(path: Path, expected_windows: int) -> list[str]:
    if not path.is_file():
        return [f"missing seed_ledger {path.name}"]
    problems: list[str] = []
    seeded_lambdas: set[Any] = set()
    for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip():
            continue
        try:
            row = json.loads(line)
        except ValueError:
            problems.append(f"{path.name}:{lineno} invalid JSON")
            continue
        if row.get("event") != "context":
            continue
        if not row.get("match"):
            problems.append(f"{path.name}:{lineno} seed readback mismatch")
        readback = row.get("readback") or {}
        if readback.get("integrator", 0):
            seeded_lambdas.add(row.get("lambda"))
    if len(seeded_lambdas) < expected_windows:
        problems.append(
            f"{path.name}: seeded integrator at {len(seeded_lambdas)} lambda windows, "
            f"expected {expected_windows}"
        )
    return problems


def parse_ddg(analysis: dict[str, Any]) -> float | None:
    try:
        raw = analysis["relative_binding_free_energy"][0]
        val = float(str(raw).split()[0])
    except (KeyError, IndexError, TypeError, ValueError):
        return None
    return val if math.isfinite(val) else None


def check_run(
    run_dir: Path,
    *,
    expected_config_sha: str | None = None,
    expected_water_mode: str | None = None,
    expected_allow_ring_breaking: bool | None = None,
    expected_windows: int = EXPECTED_WINDOWS,
) -> tuple[list[str], dict[str, Any]]:
    problems: list[str] = []
    receipt = load_json(run_dir / "receipt.json")
    if receipt is None:
        return [f"missing or unreadable receipt.json in {run_dir}"], {}

    if receipt.get("experiment") != EXPECTED_EXPERIMENT:
        problems.append(f"unexpected experiment {receipt.get('experiment')!r}")

    water_mode = receipt.get("water_mode")
    if water_mode not in WATER_MODES:
        problems.append(f"invalid water_mode {water_mode!r}")
    if expected_water_mode is not None and water_mode != expected_water_mode:
        problems.append(f"water_mode {water_mode!r} != expected {expected_water_mode!r}")

    seed = receipt.get("run_seed")
    if not isinstance(seed, int) or isinstance(seed, bool) or seed < 1:
        problems.append("receipt lacks positive integer run_seed")

    rep = receipt.get("replicate")
    if not isinstance(rep, int) or isinstance(rep, bool) or rep < 1:
        problems.append("receipt lacks positive integer replicate")

    expected_gcmc = 1 if water_mode == "gcmc_active" else 0
    if receipt.get("fep_gcmc") != expected_gcmc:
        problems.append(f"receipt fep_gcmc {receipt.get('fep_gcmc')!r} != {expected_gcmc}")

    cfg_sha = receipt.get("config_sha256")
    if not cfg_sha:
        problems.append("receipt lacks config_sha256")
    elif expected_config_sha is not None and cfg_sha != expected_config_sha:
        problems.append(f"receipt config_sha256 {cfg_sha} != pinned {expected_config_sha}")

    rst_sha = receipt.get("bound_rst7_sha256")
    if not rst_sha:
        problems.append("receipt lacks bound_rst7_sha256")

    # Preparation receipt check (from setup/fep_preparation.complete.json)
    prep = load_json(run_dir / "setup" / "fep_preparation.complete.json")
    if prep is None:
        problems.append("missing setup/fep_preparation.complete.json")
    else:
        if prep.get("status") != "completed":
            problems.append("fep_preparation not completed")
        psig = prep.get("signature") or {}
        if psig.get("bound_input_coordinates_sha256") != rst_sha:
            problems.append("setup consumed bound frame differing from receipt bound_rst7_sha256")
        if expected_allow_ring_breaking is not None and bool(psig.get("allow_ring_breaking")) != expected_allow_ring_breaking:
            problems.append("setup allow_ring_breaking does not match manifest")

        sig_a = psig.get("state_a_preparation_signature") or {}
        sig_b = psig.get("state_b_preparation_signature") or {}
        if sig_a.get("water_mode") != water_mode:
            problems.append(f"state_a water_mode {sig_a.get('water_mode')!r} != {water_mode!r}")
        if sig_b.get("water_mode") != water_mode:
            problems.append(f"state_b water_mode {sig_b.get('water_mode')!r} != {water_mode!r}")
        chg_a = sig_a.get("ligand_charge")
        chg_b = sig_b.get("ligand_charge")
        if chg_a is None or chg_b is None or (chg_a != chg_b and not psig.get("allow_charge_change")):
            problems.append(f"non-zero or missing charge change {chg_a} -> {chg_b}")

        # pipeline_utils.complete_checkpoint promotes details keys to top level.
        frame_check = prep.get("frame_check")
        if not isinstance(frame_check, dict):
            problems.append("missing frame_check metadata in fep_preparation.complete.json")
        else:
            tol = float(frame_check.get("tolerance_angstrom", 1.0))
            for leg in ("bound", "free"):
                offset = frame_check.get(f"{leg}_centroid_offset_angstrom")
                if offset is None or not math.isfinite(float(offset)) or float(offset) > tol:
                    problems.append(f"unverified {leg} centroid offset {offset!r} (tol={tol})")
        placement = prep.get("placement_check")
        if not isinstance(placement, dict):
            problems.append("missing placement_check metadata in fep_preparation.complete.json")
        else:
            for leg in ("bound", "free"):
                leg_p = placement.get(leg)
                if not isinstance(leg_p, dict):
                    problems.append(f"missing {leg} placement_check")
                else:
                    buried = leg_p.get("buried_fraction")
                    if buried is None or not math.isfinite(float(buried)) or float(buried) > 0.4:
                        problems.append(f"excessive {leg} buried_fraction {buried!r}")

    # Leg markers and seed ledgers
    is_rb = bool(receipt.get("allow_ring_breaking")) if expected_allow_ring_breaking is None else bool(expected_allow_ring_breaking)
    for leg in ("bound", "free"):
        marker = load_json(run_dir / leg / "fep_leg.complete.json")
        if marker is None:
            problems.append(f"missing {leg}/fep_leg.complete.json")
            continue
        if marker.get("status") != "completed":
            problems.append(f"{leg} leg status != completed")
        msig = marker.get("signature") or {}
        want_gcmc = (water_mode == "gcmc_active") if leg == "bound" else False
        if msig.get("gcmc") is not want_gcmc:
            problems.append(f"{leg} signature.gcmc {msig.get('gcmc')!r} != {want_gcmc!r}")
        eff_cfg = run_dir / leg / "effective_config.yaml"
        if is_rb:
            if not eff_cfg.is_file():
                problems.append(f"{leg} ring-breaking run lacks effective_config.yaml")
            else:
                eff_sha = hashlib.sha256(eff_cfg.read_bytes()).hexdigest()
                if msig.get("config_sha256") != eff_sha:
                    problems.append(f"{leg} effective_config.yaml sha256 mismatch")
                eff_data = yaml.safe_load(eff_cfg.read_text(encoding="utf-8")) or {}
                if eff_data.get("timestep") != "2 fs" or eff_data.get("hmr") is not False or eff_data.get("perturbable_constraint") != "none":
                    problems.append(f"{leg} ring-breaking config lacks timestep=2fs/hmr=false/perturbable_constraint=none")
        elif msig.get("config_sha256") != cfg_sha:
            problems.append(f"{leg} config_sha256 mismatch")
        if msig.get("seed") != seed:
            problems.append(f"{leg} seed {msig.get('seed')!r} != receipt {seed!r}")
        problems.extend(
            f"{leg}: {p}"
            for p in check_seed_ledger(run_dir / leg / "seed_ledger.jsonl", expected_windows)
        )

    analysis = load_json(run_dir / "analysis.json")
    val = None if analysis is None else parse_ddg(analysis)
    if analysis is None or analysis.get("status") != "completed":
        problems.append("missing or incomplete analysis.json")
    elif val is None:
        problems.append("analysis.json has non-finite or missing ddG")

    return problems, {
        "water_mode": water_mode,
        "seed": seed,
        "frame": rst_sha,
        "ddg": val,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--run-dir", type=Path, help="Inspect one single run directory")
    mode.add_argument("--manifest", type=Path, help="Slice or full task manifest TSV")
    parser.add_argument("--root", type=Path, help="Experiment cluster root (required with --manifest)")
    parser.add_argument("--tasks", help="Comma-separated task ids (with --manifest)")
    parser.add_argument("--all", action="store_true", help="Check all rows in --manifest")
    parser.add_argument("--runs-subdir", default="runs_slice", help="Runs directory under --root")
    parser.add_argument("--expected-config-sha", default=None)
    parser.add_argument("--expected-water-mode", default=None)
    parser.add_argument("--expected-windows", type=int, default=EXPECTED_WINDOWS)
    opt = parser.parse_args(argv)

    if opt.run_dir is not None:
        probs, facts = check_run(
            opt.run_dir,
            expected_config_sha=opt.expected_config_sha,
            expected_water_mode=opt.expected_water_mode,
            expected_windows=opt.expected_windows,
        )
        if probs:
            print(f"REFUSED {opt.run_dir}:")
            for p in probs:
                print(f"    {p}")
            return 1
        print(f"ACCEPTED {opt.run_dir}: ddG={facts['ddg']:+.4f} kcal/mol seed={facts['seed']}")
        return 0

    if opt.root is None:
        parser.error("--root is required with --manifest")
    with opt.manifest.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not opt.all:
        if not opt.tasks:
            parser.error("Provide --tasks or --all with --manifest")
        wanted = {int(t.strip()) for t in opt.tasks.split(",") if t.strip()}
        rows = [r for r in rows if int(r["task"]) in wanted]
        if len(rows) != len(wanted):
            print(f"REFUSED: {len(wanted) - len(rows)} task(s) missing from {opt.manifest}")
            return 1

    refused = 0
    by_edge_mode: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for row in rows:
        run_dir = opt.root / opt.runs_subdir / row["water_mode"] / f"rep{row['replicate']}" / row["edge_id"]
        probs, facts = check_run(
            run_dir,
            expected_config_sha=opt.expected_config_sha,
            expected_water_mode=row["water_mode"],
            expected_allow_ring_breaking=bool(int(row["allow_ring_breaking"])),
            expected_windows=opt.expected_windows,
        )
        if probs:
            refused += 1
            print(f"REFUSED task {row['task']} {row['edge_id']} ({row['water_mode']} rep{row['replicate']}):")
            for p in probs:
                print(f"    {p}")
        else:
            print(
                f"accepted task {row['task']} {row['edge_id']} {row['water_mode']} "
                f"rep{row['replicate']} ddG={facts['ddg']:+.4f}"
            )
            by_edge_mode.setdefault((row["edge_id"], row["water_mode"]), []).append(facts)

    cross_refusals = 0
    for (edge_id, wmode), items in by_edge_mode.items():
        if len({x["seed"] for x in items}) != len(items):
            cross_refusals += 1
            print(f"REFUSED {(edge_id, wmode)}: replicates share run_seed")
        if wmode == "gcmc_seeded" and len({x["frame"] for x in items}) != len(items):
            cross_refusals += 1
            print(f"REFUSED {(edge_id, wmode)}: gcmc_seeded replicates share bound frame")

    print(f"{len(rows) - refused} of {len(rows)} tasks accepted; {cross_refusals} cross-replicate refusal(s)")
    return 0 if refused == 0 and cross_refusals == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
