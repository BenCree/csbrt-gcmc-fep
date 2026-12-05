#!/usr/bin/env python3
"""Content acceptance checker for hsp90_3rlp_openfe OpenFE RelativeHybridTopologyProtocol runs.

A run directory is accepted only when ALL of the following hold, verified from
the run's own receipts, preparation checkpoints, OpenMM hybrid system checks,
seed ledgers, and MBAR analysis outputs:
  1. receipt.json exists with experiment == "hsp90_3rlp_openfe", valid water_mode
     in (unseeded_dry, crystal_retained, gcmc_seeded), positive int replicate and
     run_seed, non-empty config_sha256 matching pin, and non-empty
     bound_rst7_sha256 when water_mode == "gcmc_seeded".
  2. setup/fep_preparation.complete.json is completed with matching water_mode,
     chg_diff == 0 (unless allow_charge_change), allow_ring_breaking matching
     manifest, valid retained_waters_in_receptor_pdb and pocket_waters_6a for the
     water_mode, finite frame_check (protein_ca_rmsd_angstrom <= 5.0 and
     mapped_core_rmsd_angstrom <= 1.0), matching settings_sha256, and matching
     bound_input_coordinates_sha256 for gcmc_seeded.
  3. bound/fep_leg.complete.json, free/fep_leg.complete.json, and their
     result.json files record status == "completed", n_lambda_windows >=
     expected_windows, |built_system_net_charge_e| <= 1e-2, matching leg and
     seed, and finite leg free energies.
  4. bound/seed_ledger.jsonl and free/seed_ledger.jsonl record zero mismatched
     contexts, >= 1 context row with readback integrator seed > 0, and >= 1
     host_rng row with positive requested seed.
  5. analysis.json is completed with finite ddG and finite adjacent MBAR
     overlaps on both legs.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys
from typing import Any


EXPECTED_EXPERIMENT = "hsp90_3rlp_openfe"
EXPECTED_WINDOWS = 11
WATER_MODES = ("unseeded_dry", "crystal_retained", "gcmc_seeded")
CHARGE_TOLERANCE_E = 1.0e-2
CA_RMSD_LIMIT_A = 5.0
CORE_RMSD_LIMIT_A = 1.0


def load_json(path: Path) -> dict[str, Any] | None:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except (OSError, ValueError):
        return None


def check_seed_ledger(path: Path) -> list[str]:
    """Validate an OpenFE ContextCache seed_ledger.jsonl without guessing."""
    if not path.is_file():
        return [f"missing seed_ledger {path.name}"]
    problems: list[str] = []
    contexts: list[dict[str, Any]] = []
    has_positive_integrator = False
    has_host_rng = False
    for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip():
            continue
        try:
            row = json.loads(line)
        except ValueError:
            problems.append(f"{path.name}:{lineno} invalid JSON")
            continue
        event = row.get("event")
        if event == "context":
            contexts.append(row)
            if not row.get("match"):
                problems.append(f"{path.name}:{lineno} seed readback mismatch")
            readback = row.get("readback") or {}
            integ = readback.get("integrator", 0)
            if isinstance(integ, int) and not isinstance(integ, bool) and integ > 0:
                has_positive_integrator = True
        elif event == "host_rng":
            req = row.get("requested", 0)
            if isinstance(req, int) and not isinstance(req, bool) and req > 0:
                has_host_rng = True
    if not contexts:
        problems.append(f"{path.name}: zero OpenMM Context rows recorded")
    elif not has_positive_integrator:
        problems.append(f"{path.name}: no Context row with readback integrator seed > 0")
    if not has_host_rng:
        problems.append(f"{path.name}: missing positive host_rng seed row")
    return problems


def parse_ddg(analysis: dict[str, Any]) -> float | None:
    val = analysis.get("ddg_kcal_mol")
    if val is not None and not isinstance(val, bool):
        try:
            fval = float(val)
            if math.isfinite(fval):
                return fval
        except (TypeError, ValueError):
            pass
    try:
        raw = analysis["relative_binding_free_energy"][0]
        fval = float(str(raw).split()[0])
    except (KeyError, IndexError, TypeError, ValueError):
        return None
    return fval if math.isfinite(fval) else None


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

    cfg_sha = receipt.get("config_sha256")
    if not cfg_sha:
        problems.append("receipt lacks config_sha256")
    elif expected_config_sha is not None and cfg_sha != expected_config_sha:
        problems.append(f"receipt config_sha256 {cfg_sha} != pinned {expected_config_sha}")

    rst_sha = receipt.get("bound_rst7_sha256")
    if water_mode == "gcmc_seeded" and not rst_sha:
        problems.append("gcmc_seeded receipt lacks bound_rst7_sha256")

    prep = load_json(run_dir / "setup" / "fep_preparation.complete.json")
    if prep is None:
        problems.append("missing setup/fep_preparation.complete.json")
    else:
        if prep.get("status") != "completed":
            problems.append("fep_preparation not completed")
        psig = prep.get("signature") or {}
        prep_mode = prep.get("water_mode") if "water_mode" in prep else psig.get("water_mode")
        if prep_mode != water_mode:
            problems.append(f"setup water_mode {prep_mode!r} != receipt {water_mode!r}")

        prep_cfg_sha = prep.get("settings_sha256") or psig.get("settings_sha256")
        if not prep_cfg_sha:
            problems.append("setup lacks settings_sha256")
        elif cfg_sha and prep_cfg_sha != cfg_sha:
            problems.append(f"setup settings_sha256 {prep_cfg_sha} != receipt {cfg_sha}")

        if expected_allow_ring_breaking is not None:
            prep_rb = prep.get("allow_ring_breaking")
            if prep_rb is None:
                prep_rb = psig.get("allow_ring_breaking")
            if bool(prep_rb) != expected_allow_ring_breaking:
                problems.append("setup allow_ring_breaking does not match manifest")

        chg_diff = prep.get("chg_diff")
        allow_cc = bool(prep.get("allow_charge_change") or psig.get("allow_charge_change"))
        if chg_diff is None or isinstance(chg_diff, bool) or (int(chg_diff) != 0 and not allow_cc):
            problems.append(f"non-zero or missing chg_diff {chg_diff!r}")

        retained_waters = prep.get("retained_waters_in_receptor_pdb")
        pocket_6a = prep.get("pocket_waters_6a")
        if retained_waters is None or isinstance(retained_waters, bool):
            problems.append("missing retained_waters_in_receptor_pdb")
        elif water_mode == "unseeded_dry" and int(retained_waters) != 0:
            problems.append(f"unseeded_dry retained {retained_waters} waters (expected 0)")
        elif water_mode in ("crystal_retained", "gcmc_seeded") and int(retained_waters) < 3:
            problems.append(f"{water_mode} retained {retained_waters} waters (expected >= 3)")

        if pocket_6a is None or isinstance(pocket_6a, bool) or int(pocket_6a) < 0:
            problems.append("missing pocket_waters_6a")
        elif water_mode == "unseeded_dry" and int(pocket_6a) != 0:
            problems.append(f"unseeded_dry has {pocket_6a} 6A pocket waters (expected 0)")
        elif water_mode == "crystal_retained" and int(pocket_6a) < 1:
            problems.append(f"crystal_retained has {pocket_6a} 6A pocket waters (expected >= 1)")

        if water_mode == "gcmc_seeded":
            bound_sha = prep.get("bound_input_coordinates_sha256") or psig.get("bound_input_coordinates_sha256")
            if not rst_sha or bound_sha != rst_sha:
                problems.append("setup consumed bound frame differing from receipt bound_rst7_sha256")

        frame_check = prep.get("frame_check")
        if not isinstance(frame_check, dict):
            problems.append("missing frame_check metadata in fep_preparation.complete.json")
        else:
            ca_rmsd = frame_check.get("protein_ca_rmsd_angstrom")
            core_rmsd = frame_check.get("mapped_core_rmsd_angstrom")
            if ca_rmsd is None or not math.isfinite(float(ca_rmsd)) or float(ca_rmsd) > CA_RMSD_LIMIT_A:
                problems.append(f"excessive or invalid protein_ca_rmsd_angstrom {ca_rmsd!r}")
            if core_rmsd is None or not math.isfinite(float(core_rmsd)) or float(core_rmsd) > CORE_RMSD_LIMIT_A:
                problems.append(f"excessive or invalid mapped_core_rmsd_angstrom {core_rmsd!r}")

    for leg in ("bound", "free"):
        marker = load_json(run_dir / leg / "fep_leg.complete.json")
        if marker is None:
            problems.append(f"missing {leg}/fep_leg.complete.json")
            continue
        if marker.get("status") != "completed":
            problems.append(f"{leg} leg status != completed")
        msig = marker.get("signature") or {}
        if msig.get("leg") != leg:
            problems.append(f"{leg} signature.leg {msig.get('leg')!r} != {leg!r}")
        if msig.get("seed") != seed:
            problems.append(f"{leg} seed {msig.get('seed')!r} != receipt {seed!r}")

        n_win = marker.get("n_lambda_windows")
        if not isinstance(n_win, int) or isinstance(n_win, bool) or n_win < expected_windows:
            problems.append(f"{leg} n_lambda_windows {n_win!r} < {expected_windows}")

        res = load_json(run_dir / leg / "result.json")
        if res is None:
            problems.append(f"missing {leg}/result.json")
        else:
            net_q = res.get("built_system_net_charge_e")
            if net_q is None or not math.isfinite(float(net_q)) or abs(float(net_q)) > CHARGE_TOLERANCE_E:
                problems.append(f"{leg} built_system_net_charge_e {net_q!r} exceeds {CHARGE_TOLERANCE_E} e")
            est = res.get("unit_estimate_kcal_mol")
            if est is None or not math.isfinite(float(est)):
                problems.append(f"{leg} unit_estimate_kcal_mol {est!r} not finite")

        problems.extend(f"{leg}: {p}" for p in check_seed_ledger(run_dir / leg / "seed_ledger.jsonl"))

    analysis = load_json(run_dir / "analysis.json")
    val = None if analysis is None else parse_ddg(analysis)
    if analysis is None or analysis.get("status") != "completed":
        problems.append("missing or incomplete analysis.json")
    elif val is None:
        problems.append("analysis.json has non-finite or missing ddG")
    else:
        for ov_key in ("bound_adjacent_overlap_minimum", "free_adjacent_overlap_minimum"):
            ov_val = analysis.get(ov_key)
            if ov_val is None or not math.isfinite(float(ov_val)):
                problems.append(f"analysis.json lacks finite {ov_key}")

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
