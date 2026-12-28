#!/usr/bin/env python3
"""Two-sided content acceptance checker for 22-window OpenFE + SPO-GCMC + TI/BAR/MBAR runs."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys
from typing import Any

EXPECTED_EXPERIMENT = "hsp90_3rlp_openfe_22win_spo_ti_completion"
EXPECTED_WINDOWS = 22
WATER_MODES = ("crystal_retained", "gcmc_seeded")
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


def _is_finite_number(val: Any) -> bool:
    if val is None or isinstance(val, bool):
        return False
    try:
        return math.isfinite(float(val))
    except (TypeError, ValueError):
        return False


def check_run(
    run_dir: Path,
    *,
    expected_config_sha: str | None = None,
    expected_fallback_sha: str | None = None,
    expected_water_mode: str | None = None,
    expected_windows: int = EXPECTED_WINDOWS,
    smoke: bool = False,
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
    allowed_shas = {s for s in (expected_config_sha, expected_fallback_sha) if s}
    if not cfg_sha:
        problems.append("receipt lacks config_sha256")
    elif allowed_shas and cfg_sha not in allowed_shas:
        problems.append(f"receipt config_sha256 {cfg_sha} not in allowed pinned SHAs")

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
        elif allowed_shas and prep_cfg_sha not in allowed_shas:
            problems.append(f"setup settings_sha256 {prep_cfg_sha} not in allowed pinned SHAs")

        chg_diff = prep.get("chg_diff")
        if chg_diff is None or isinstance(chg_diff, bool) or int(chg_diff) != 0:
            problems.append(f"non-zero or missing chg_diff {chg_diff!r}")

        retained_waters = prep.get("retained_waters_in_receptor_pdb")
        pocket_6a = prep.get("pocket_waters_6a")
        if retained_waters is None or isinstance(retained_waters, bool) or int(retained_waters) < 3:
            problems.append(f"{water_mode} retained {retained_waters} waters (expected >= 3)")
        if pocket_6a is None or isinstance(pocket_6a, bool) or int(pocket_6a) < 0:
            problems.append("missing pocket_waters_6a")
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
            if not _is_finite_number(ca_rmsd) or float(ca_rmsd) > CA_RMSD_LIMIT_A:
                problems.append(f"excessive or invalid protein_ca_rmsd_angstrom {ca_rmsd!r}")
            if not _is_finite_number(core_rmsd) or float(core_rmsd) > CORE_RMSD_LIMIT_A:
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
        if not isinstance(n_win, int) or isinstance(n_win, bool) or n_win != expected_windows:
            problems.append(f"{leg} n_lambda_windows {n_win!r} != {expected_windows}")

        res = load_json(run_dir / leg / "result.json")
        if res is None:
            problems.append(f"missing {leg}/result.json")
        else:
            net_q = res.get("built_system_net_charge_e")
            if not _is_finite_number(net_q) or abs(float(net_q)) > CHARGE_TOLERANCE_E:
                problems.append(f"{leg} built_system_net_charge_e {net_q!r} exceeds {CHARGE_TOLERANCE_E} e")
            est = res.get("unit_estimate_kcal_mol")
            if not _is_finite_number(est):
                problems.append(f"{leg} unit_estimate_kcal_mol {est!r} not finite")

        diag = load_json(run_dir / leg / "leg_diagnostics.json")
        if diag is None:
            problems.append(f"missing {leg}/leg_diagnostics.json")
        elif not smoke:
            for key in ("dg_mbar_kcal_mol", "dg_bar_kcal_mol", "dg_ti_kcal_mol", "min_adjacent_overlap"):
                if not _is_finite_number(diag.get(key)):
                    problems.append(f"{leg} leg_diagnostics.json missing/non-finite {key}")
            thermo = diag.get("thermodynamics") or {}
            for tkey in ("potential_kj_mol", "temperature_K", "volume_nm3", "density_g_ml", "pressure_bar"):
                sub = thermo.get(tkey) or {}
                if not _is_finite_number(sub.get("mean")) or float(sub.get("n_eff", 0.0)) <= 0.0:
                    problems.append(f"{leg} thermodynamics.{tkey} missing finite mean or n_eff")

        problems.extend(f"{leg}: {p}" for p in check_seed_ledger(run_dir / leg / "seed_ledger.jsonl"))

    analysis = load_json(run_dir / "analysis.json")
    if analysis is None or analysis.get("status") != "completed":
        problems.append("missing or incomplete analysis.json")
    else:
        required_keys = ["ddg_kcal_mol", "bound_adjacent_overlap_minimum", "free_adjacent_overlap_minimum"]
        if not smoke:
            required_keys.extend(["ddg_mbar_kcal_mol", "ddg_bar_kcal_mol", "ddg_ti_kcal_mol"])
        for key in required_keys:
            if not _is_finite_number(analysis.get(key)):
                problems.append(f"analysis.json missing or non-finite {key}")

    summary = {
        "run_dir": str(run_dir),
        "accepted": len(problems) == 0,
        "problems": problems,
        "ddg_mbar_kcal_mol": analysis.get("ddg_mbar_kcal_mol") if analysis else None,
        "ddg_bar_kcal_mol": analysis.get("ddg_bar_kcal_mol") if analysis else None,
        "ddg_ti_kcal_mol": analysis.get("ddg_ti_kcal_mol") if analysis else None,
        "bound_adjacent_overlap_minimum": analysis.get("bound_adjacent_overlap_minimum") if analysis else None,
        "free_adjacent_overlap_minimum": analysis.get("free_adjacent_overlap_minimum") if analysis else None,
    }
    return problems, summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run-dir", type=Path, default=None)
    ap.add_argument("--manifest", type=Path, default=None)
    ap.add_argument("--runs-root", type=Path, default=None)
    ap.add_argument("--expected-config-sha", default=None)
    ap.add_argument("--expected-fallback-sha", default=None)
    ap.add_argument("--expected-water-mode", default=None)
    ap.add_argument("--expected-windows", type=int, default=EXPECTED_WINDOWS)
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args(argv)

    if args.run_dir is not None:
        probs, summ = check_run(
            args.run_dir.resolve(),
            expected_config_sha=args.expected_config_sha,
            expected_fallback_sha=args.expected_fallback_sha,
            expected_water_mode=args.expected_water_mode,
            expected_windows=args.expected_windows,
            smoke=args.smoke,
        )
        print(json.dumps(summ, indent=2), flush=True)
        return 0 if not probs else 1

    if args.manifest is None or args.runs_root is None:
        ap.error("Provide --run-dir or both --manifest and --runs-root")

    seen_seeds: dict[tuple[str, str], dict[int, int]] = {}
    all_ok = True
    with args.manifest.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for row in rows:
        tid = int(row["task"])
        edge_id = row["edge_id"]
        mode = row["water_mode"]
        rep = int(row["replicate"])
        seed = int(row["run_seed"])
        seen_seeds.setdefault((edge_id, mode), {})[rep] = seed
        rdir = args.runs_root.resolve() / mode / f"rep{rep}" / edge_id
        probs, _ = check_run(
            rdir,
            expected_config_sha=args.expected_config_sha,
            expected_fallback_sha=args.expected_fallback_sha,
            expected_water_mode=mode,
            expected_windows=args.expected_windows,
            smoke=args.smoke,
        )
        if probs:
            all_ok = False
            print(f"FAIL task={tid} {edge_id} {mode} rep{rep}: {probs}", file=sys.stderr)

    for (edge_id, mode), rep_map in seen_seeds.items():
        if len(set(rep_map.values())) != len(rep_map):
            all_ok = False
            print(f"FAIL duplicate run_seed across replicates for {edge_id} {mode}: {rep_map}", file=sys.stderr)

    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
