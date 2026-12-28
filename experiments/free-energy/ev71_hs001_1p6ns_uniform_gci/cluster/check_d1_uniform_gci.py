#!/usr/bin/env python3
"""Guard-7 content-verifying receipt checker for ev71_hs001_1p6ns_uniform_gci.

Validates each task receipt ``data/receipts/task_XX.receipt.json``:
1. ``status == "completed"`` and ``stage == "d1_uniform_gci_rex_task"``.
2. Pinned ``ev71_2a_x7259a_uvt2.{prmtop,rst7}`` SHA-256 digests.
3. ``boundary_mode == "permeable"``, ``proposal_mode == "uniform"``, and ``fix_n0_hastings is True``.
4. Non-``g0/g1`` execution host (``sm_75`` cards excluded).
5. Complete 44-window overlap-dense Adams ``B`` schedule (``DENSE_B_44``, containing all 36
   ``CONVERGED_B_36`` windows with ``max dB <= 0.875`` over ``[-24.25, -4.0]``).
6. ``cycles == 320``, ``md_steps_per_cycle == 2500``, ``window_sampling_ns == 1.60``,
   ``attempts_per_cycle == 400``, ``swaps_per_cycle == 88``, ``44`` valid XML states, and ``44`` thermo CSVs.
7. Connected 44-state swap graph (``state_graph_connected is True``,
   ``min_pair_swap_acceptance_rate > 0.0``, ``overall_swap_acceptance_rate >= 0.05``).
8. Ghost buffer ``minimum_ghost_pool_overall >= 20``.
9. Finite ``GC-TI``, ``Ross-2017``, ``BAR``, and ``1D GC-MBAR`` free energies and overlaps.
10. Finite ``E/P/T/V/Density`` diagnostics with ``290.0 <= thermo_temperature_mean_K <= 310.0 K``.
11. ``44`` window CSV, JSON, and thermo SHA-256 maps (plus optional on-disk re-hashing).
12. ``k_packed == 4`` and Guard-8 ``gpu_hours == wall_seconds * gres_gpu / (3600 * 4)`` within ``1.5e-3 h``.
"""

from __future__ import annotations

import argparse
import copy
import csv
import glob
import hashlib
import json
import math
from pathlib import Path
import sys
from typing import Any


EXPECTED_PRMTOP_SHA256 = "9eb45c9324cc7fda51a80ad5c4621923137785cd800a140b067ecdd97c727a0b"
EXPECTED_RST7_SHA256 = "b52095f9c66822b4ffd18743fd40232d1dd1309e8a430d3afe14066b02d03207"

CONVERGED_B_36 = [
    -30.0, -28.0, -26.5, -25.25, -24.25,
    -23.5, -23.15, -22.8, -22.45, -22.1, -21.75, -21.4, -21.05, -20.7, -20.35,
    -20.0, -19.65, -19.3, -18.95, -18.6, -18.25, -17.9, -17.55, -17.2, -16.85,
    -16.5, -16.15, -15.8, -15.0, -13.8, -12.4, -10.8, -9.2, -7.5, -5.75, -4.0,
]
TRANSITION_MIDPOINTS_8 = [-15.4, -14.4, -13.1, -11.6, -10.0, -8.35, -6.625, -4.875]
DENSE_B_44 = sorted(CONVERGED_B_36 + TRANSITION_MIDPOINTS_8)

FORBIDDEN_HOSTS = {"g0", "g1"}

THERMO_REQUIRED_KEYS = (
    "thermo_pot_energy_mean_kcal_mol",
    "thermo_pot_energy_drift_sd",
    "thermo_pot_energy_neff",
    "thermo_kin_energy_mean_kcal_mol",
    "thermo_temperature_mean_K",
    "thermo_temperature_drift_sd",
    "thermo_temperature_neff",
    "thermo_volume_mean_nm3",
    "thermo_volume_drift_sd",
    "thermo_density_mean_g_cm3",
    "thermo_density_drift_sd",
    "thermo_density_neff",
    "thermo_pressure_mean_bar",
    "thermo_pressure_drift_sd",
    "thermo_pressure_neff",
)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for blk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(blk)
    return h.hexdigest()


def check_b_schedule_44(b_raw: Any) -> list[str]:
    """Validate 44-window overlap-dense Adams B schedule and subset invariants."""
    reasons: list[str] = []
    if not isinstance(b_raw, list) or len(b_raw) != 44:
        return ["b_schedule_length_not_44"]
    try:
        b_vals = [float(v) for v in b_raw]
    except (TypeError, ValueError):
        return ["non_numeric_b_schedule"]
    if any(not math.isfinite(v) for v in b_vals) or any(
        b_vals[i] >= b_vals[i + 1] for i in range(len(b_vals) - 1)
    ):
        reasons.append("non_monotonic_or_non_finite_b_schedule")
        return reasons
    for ref_b in CONVERGED_B_36:
        if not any(abs(v - ref_b) <= 1.0e-6 for v in b_vals):
            reasons.append("missing_canonical_36_subset_window")
            break
    dense_pairs = [
        b_vals[i + 1] - b_vals[i]
        for i in range(len(b_vals) - 1)
        if b_vals[i] >= -24.25 - 1.0e-6
    ]
    if not dense_pairs or max(dense_pairs) > 0.875 + 1.0e-6:
        reasons.append("dense_zone_spacing_exceeds_0p875")
    return reasons


def check_d1_uniform_receipt(
    doc: dict[str, Any],
    *,
    seen_seeds: set[int] | None = None,
    expected_row: dict[str, Any] | None = None,
    verify_run_dir: bool = False,
    min_overall_swap_rate: float = 0.05,
    min_ghost_pool_floor: int = 20,
) -> tuple[bool, list[str]]:
    """Validate one D1 44-window 320-cycle 1.60 ns/window uniform Loch GCI receipt."""
    reasons: list[str] = []

    if doc.get("status") != "completed":
        reasons.append("status_not_completed")
    if doc.get("stage") != "d1_uniform_gci_rex_task":
        reasons.append(f"unexpected_stage_{doc.get('stage')!r}")

    if str(doc.get("input_prmtop_sha256", "")) != EXPECTED_PRMTOP_SHA256:
        reasons.append("prmtop_sha256_mismatch")
    if str(doc.get("input_rst7_sha256", "")) != EXPECTED_RST7_SHA256:
        reasons.append("rst7_sha256_mismatch")

    host_raw = str(doc.get("hostname", "")).strip()
    if not host_raw:
        reasons.append("missing_hostname")
    else:
        short_host = host_raw.split(".", 1)[0].lower()
        if short_host in FORBIDDEN_HOSTS:
            reasons.append(f"forbidden_host_{short_host}")

    if str(doc.get("boundary_mode", "")) != "permeable":
        reasons.append(f"wrong_boundary_mode_{doc.get('boundary_mode')!r}")
    if str(doc.get("proposal_mode", "")) != "uniform":
        reasons.append(f"wrong_proposal_mode_{doc.get('proposal_mode')!r}")
    if doc.get("fix_n0_hastings") is not True:
        reasons.append("fix_n0_hastings_not_true")

    n_win = int(doc.get("num_windows", -1))
    b_raw = doc.get("b_schedule")
    n_raw = doc.get("mean_n_curve")
    if n_win != 44:
        reasons.append(f"wrong_window_count_{n_win}")
    reasons.extend(check_b_schedule_44(b_raw))
    if not isinstance(n_raw, list) or len(n_raw) != 44:
        reasons.append("mean_n_curve_length_not_44")

    if int(doc.get("cycles", -1)) != 320:
        reasons.append(f"wrong_cycles_{doc.get('cycles')!r}")
    if int(doc.get("attempts_per_cycle", -1)) != 400:
        reasons.append(f"wrong_attempts_{doc.get('attempts_per_cycle')!r}")
    if int(doc.get("md_steps_per_cycle", -1)) != 2500:
        reasons.append(f"wrong_md_steps_{doc.get('md_steps_per_cycle')!r}")
    if int(doc.get("swaps_per_cycle", -1)) != 88:
        reasons.append(f"wrong_swaps_per_cycle_{doc.get('swaps_per_cycle')!r}")
    try:
        win_ns = float(doc.get("window_sampling_ns", float("nan")))
        if not math.isfinite(win_ns) or abs(win_ns - 1.60) > 1.0e-4:
            reasons.append(f"wrong_window_sampling_ns_{doc.get('window_sampling_ns')!r}")
    except (TypeError, ValueError):
        reasons.append("non_numeric_window_sampling_ns")

    if int(doc.get("n_windows_xml_ok", -1)) != 44:
        reasons.append(f"missing_xml_{doc.get('n_windows_xml_ok')!r}")
    if int(doc.get("n_windows_thermo_ok", -1)) != 44:
        reasons.append(f"missing_thermo_{doc.get('n_windows_thermo_ok')!r}")

    if doc.get("state_graph_connected") is not True:
        reasons.append("disconnected_state_graph")
    try:
        ov_swap = float(doc.get("overall_swap_acceptance_rate", -1.0))
        min_pair = float(doc.get("min_pair_swap_acceptance_rate", -1.0))
        if not math.isfinite(ov_swap) or ov_swap < float(min_overall_swap_rate):
            reasons.append(f"low_overall_swap_rate_{ov_swap}")
        if not math.isfinite(min_pair) or min_pair <= 0.0:
            reasons.append(f"zero_pair_swap_bottleneck_{min_pair}")
    except (TypeError, ValueError):
        reasons.append("non_numeric_swap_rates")

    min_ghost = int(doc.get("minimum_ghost_pool_overall", 0))
    if min_ghost < int(min_ghost_pool_floor):
        reasons.append(f"depleted_ghost_pool_{min_ghost}")

    for key in (
        "dg_grand_kcal_mol",
        "dg_ross2017_kcal_mol",
        "dg_bar_kcal_mol",
        "dg_bar_se_kcal_mol",
        "dg_mbar_kcal_mol",
        "dg_mbar_se_kcal_mol",
        "min_adjacent_bhattacharyya_overlap",
        "gcmc_acceptance_pct_total",
    ):
        try:
            val = float(doc.get(key, float("nan")))
        except (TypeError, ValueError):
            val = float("nan")
        if not math.isfinite(val):
            reasons.append(f"non_finite_{key}")

    for tkey in THERMO_REQUIRED_KEYS:
        try:
            tval = float(doc.get(tkey, float("nan")))
        except (TypeError, ValueError):
            tval = float("nan")
        if not math.isfinite(tval):
            reasons.append(f"non_finite_{tkey}")
    try:
        tmean = float(doc.get("thermo_temperature_mean_K", float("nan")))
        if math.isfinite(tmean) and not (290.0 <= tmean <= 310.0):
            reasons.append(f"out_of_range_temperature_{tmean}")
    except (TypeError, ValueError):
        pass

    raw_seed = doc.get("seed")
    if isinstance(raw_seed, bool) or raw_seed is None:
        reasons.append("missing_seed")
    else:
        try:
            s_int = int(raw_seed)
            if s_int <= 0:
                reasons.append(f"non_positive_seed_{s_int}")
            elif seen_seeds is not None:
                if s_int in seen_seeds:
                    reasons.append(f"duplicate_seed_{s_int}")
                else:
                    seen_seeds.add(s_int)
        except (TypeError, ValueError):
            reasons.append("non_integer_seed")

    try:
        wall_s = float(doc["wall_seconds"])
        gres = int(doc["gres_gpu"])
        k_packed = int(doc["k_packed"])
        gpuh = float(doc["gpu_hours"])
        if k_packed != 4:
            reasons.append(f"wrong_k_packed_{k_packed}")
        if (
            not math.isfinite(wall_s)
            or wall_s <= 0.0
            or gres < 1
            or k_packed < 1
            or not math.isfinite(gpuh)
        ):
            reasons.append("invalid_guard8_fields")
        else:
            exp_gpuh = (wall_s * float(gres)) / (3600.0 * 4.0)
            if abs(gpuh - exp_gpuh) > 1.5e-3:
                reasons.append("unreconciled_guard8_gpu_hours")
    except (KeyError, TypeError, ValueError):
        reasons.append("missing_guard8_fields")

    csv_hashes = doc.get("window_csv_sha256", {})
    json_hashes = doc.get("window_json_sha256", {})
    thermo_hashes = doc.get("window_thermo_csv_sha256", {})
    if not isinstance(csv_hashes, dict) or len(csv_hashes) != 44:
        reasons.append("missing_44_window_csv_sha256")
    if not isinstance(json_hashes, dict) or len(json_hashes) != 44:
        reasons.append("missing_44_window_json_sha256")
    if not isinstance(thermo_hashes, dict) or len(thermo_hashes) != 44:
        reasons.append("missing_44_window_thermo_csv_sha256")

    if expected_row is not None:
        if int(doc.get("task_id", -1)) != int(expected_row["task_id"]):
            reasons.append("task_id_mismatch")
        if str(doc.get("prefix", "")) != str(expected_row["prefix"]):
            reasons.append("prefix_mismatch")
        if str(doc.get("seed_id", "")) != str(expected_row["seed_id"]):
            reasons.append("seed_id_mismatch")
        if bool(doc.get("delete_initial_waters", None)) != bool(int(expected_row["delete_initial_waters"])):
            reasons.append("delete_initial_waters_mismatch")
        if int(doc.get("seed", -1)) != int(expected_row["seed"]):
            reasons.append("manifest_seed_mismatch")
        exp_c = [float(expected_row["cx"]), float(expected_row["cy"]), float(expected_row["cz"])]
        rec_c = doc.get("sphere_centre_angstrom", [])
        if (
            not isinstance(rec_c, list)
            or len(rec_c) != 3
            or max(abs(float(a) - b) for a, b in zip(rec_c, exp_c)) > 1.0e-3
        ):
            reasons.append("sphere_centre_mismatch")
        if abs(float(doc.get("radius_angstrom", -1.0)) - float(expected_row["radius"])) > 1.0e-3:
            reasons.append("radius_mismatch")

    if verify_run_dir and not reasons:
        run_dir = Path(str(doc.get("run_dir", "")))
        prefix = str(doc.get("prefix", ""))
        for k in range(44):
            wname = f"window_{k:02d}"
            wdir = run_dir / wname
            tcsv = wdir / f"{prefix}_titration.csv"
            tjson = wdir / f"{prefix}_titration.json"
            thcsv = wdir / f"{prefix}_thermo.csv"
            if not tcsv.is_file() or not tjson.is_file() or not thcsv.is_file():
                reasons.append(f"{wname}_missing_on_disk")
                break
            if csv_hashes.get(wname) != _sha256(tcsv):
                reasons.append(f"{wname}_csv_sha256_mismatch")
                break
            if json_hashes.get(wname) != _sha256(tjson):
                reasons.append(f"{wname}_json_sha256_mismatch")
                break
            if thermo_hashes.get(wname) != _sha256(thcsv):
                reasons.append(f"{wname}_thermo_csv_sha256_mismatch")
                break

    return (len(reasons) == 0), reasons


def make_reference_clean_d1_receipt(
    task_id: int = 0,
    seed: int = 60261227,
    delete_initial_waters: bool = False,
    k_packed: int = 4,
    pack_id: int | None = None,
    hostname: str = "j0.thira.r-ccs27.riken.jp",
) -> dict[str, Any]:
    """Return one clean synthetic 44-window 320-cycle 1.60 ns/window uniform Loch receipt."""
    b_sched = list(DENSE_B_44)
    mean_n = [round(2.0 / (1.0 + math.exp(-(b + 16.0))), 4) for b in b_sched]
    seed_idx = task_id // 2
    eff_pack = (task_id // 4) if pack_id is None else int(pack_id)
    init_state = "dry_init" if delete_initial_waters else "wet_init"
    tag = "dry" if delete_initial_waters else "wet"
    wall_s = 81000.0 + 120.0 * task_id
    return {
        "stage": "d1_uniform_gci_rex_task",
        "status": "completed",
        "hostname": hostname,
        "task_id": task_id,
        "pack_id": eff_pack,
        "task_uid": f"d1_task_{task_id:02d}",
        "prefix": f"ev71hs1_d1_{tag}_s{seed_idx:02d}",
        "system_id": "ev71_2a_hs001",
        "init_state": init_state,
        "seed_id": f"seed_{seed_idx:02d}",
        "delete_initial_waters": delete_initial_waters,
        "boundary_mode": "permeable",
        "proposal_mode": "uniform",
        "fix_n0_hastings": True,
        "sphere_centre_angstrom": [13.7307, 35.1863, 42.4111],
        "radius_angstrom": 4.0,
        "seed": seed,
        "input_prmtop_sha256": EXPECTED_PRMTOP_SHA256,
        "input_rst7_sha256": EXPECTED_RST7_SHA256,
        "num_windows": 44,
        "cycles": 320,
        "attempts_per_cycle": 400,
        "md_steps_per_cycle": 2500,
        "swaps_per_cycle": 88,
        "window_sampling_ns": 1.60,
        "window_ns": 1.60,
        "aggregate_md_ns": 70.40,
        "num_ghost_waters": 100,
        "b_schedule": b_sched,
        "mean_n_curve": mean_n,
        "n_windows_xml_ok": 44,
        "n_windows_final_pdb_ok": 44,
        "n_windows_thermo_ok": 44,
        "outer_bulk_violations": 0,
        "minimum_ghost_pool_overall": 96,
        "overall_swap_acceptance_rate": 0.88,
        "min_pair_swap_acceptance_rate": 0.42,
        "state_graph_connected": True,
        "gcmc_moves_attempted_total": 5632000,
        "gcmc_moves_accepted_total": 450,
        "gcmc_moves_accepted_production_total": 225,
        "gcmc_acceptance_pct_total": 0.00799,
        "min_adjacent_bhattacharyya_overlap": 0.82,
        "min_adjacent_mbar_overlap": 0.39,
        "dg_grand_kcal_mol": -11.45,
        "dg_ross2017_kcal_mol": -11.45,
        "dg_bar_kcal_mol": -11.43,
        "dg_bar_se_kcal_mol": 0.09,
        "dg_mbar_kcal_mol": -11.44,
        "dg_mbar_se_kcal_mol": 0.08,
        "thermo_pot_energy_mean_kcal_mol": -131250.0,
        "thermo_pot_energy_drift_sd": 0.14,
        "thermo_pot_energy_neff": 145.0,
        "thermo_kin_energy_mean_kcal_mol": 27200.0,
        "thermo_temperature_mean_K": 300.04,
        "thermo_temperature_drift_sd": 0.08,
        "thermo_temperature_neff": 155.0,
        "thermo_volume_mean_nm3": 495.2,
        "thermo_volume_drift_sd": 0.0,
        "thermo_density_mean_g_cm3": 1.018,
        "thermo_density_drift_sd": 0.04,
        "thermo_density_neff": 150.0,
        "thermo_pressure_mean_bar": 12.5,
        "thermo_pressure_drift_sd": 0.12,
        "thermo_pressure_neff": 78.0,
        "window_csv_sha256": {f"window_{k:02d}": f"{k:064x}" for k in range(44)},
        "window_json_sha256": {f"window_{k:02d}": f"{k + 100:064x}" for k in range(44)},
        "window_thermo_csv_sha256": {f"window_{k:02d}": f"{k + 200:064x}" for k in range(44)},
        "gres_gpu": 1,
        "k_packed": k_packed,
        "wall_seconds": wall_s,
        "gpu_hours": round(wall_s / (3600.0 * float(k_packed)), 6),
    }


def make_planted_corrupt_d1_receipts() -> list[tuple[str, dict[str, Any]]]:
    """Generate 8 distinct defective 44-window 320-cycle uniform receipts for refusal testing."""
    base = make_reference_clean_d1_receipt(
        task_id=0, seed=60261227, delete_initial_waters=False, k_packed=4, pack_id=0
    )

    d0 = copy.deepcopy(base)
    d0["input_prmtop_sha256"] = "0" * 64

    d1 = copy.deepcopy(base)
    d1["proposal_mode"] = "spo_water_dominated"

    d2 = copy.deepcopy(base)
    d2["fix_n0_hastings"] = False

    d3 = copy.deepcopy(base)
    d3["cycles"] = 240
    d3["window_sampling_ns"] = 1.20

    d4 = copy.deepcopy(base)
    d4["dg_mbar_kcal_mol"] = "NaN"

    d5 = copy.deepcopy(base)
    d5["min_pair_swap_acceptance_rate"] = 0.0
    d5["state_graph_connected"] = False

    d6 = copy.deepcopy(base)
    d6["thermo_temperature_mean_K"] = 450.0

    d7 = copy.deepcopy(base)
    d7["gpu_hours"] = 22.500000

    return [
        ("corrupt_prmtop_sha", d0),
        ("corrupt_spo_mode_instead_of_uniform", d1),
        ("corrupt_n0_hastings_off", d2),
        ("corrupt_240cyc_instead_of_320", d3),
        ("corrupt_nan_dg_mbar", d4),
        ("corrupt_disconnected_swap", d5),
        ("corrupt_unphysical_temp", d6),
        ("corrupt_guard8_gpuh", d7),
    ]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--glob", required=True)
    ap.add_argument("--min-count", type=int, default=16)
    ap.add_argument("--tasks-tsv", type=Path, default=None)
    ap.add_argument("--only-task-id", type=int, default=None)
    ap.add_argument("--verify-run-dir", action="store_true")
    args = ap.parse_args(argv)

    paths = sorted(Path(p) for p in glob.glob(args.glob))
    if len(paths) < int(args.min_count):
        print(
            f"FAIL: found {len(paths)} receipts matching {args.glob!r}, expected >= {args.min_count}",
            file=sys.stderr,
        )
        return 1

    rows_by_tid: dict[int, dict[str, Any]] = {}
    if args.tasks_tsv is not None and args.tasks_tsv.is_file():
        with args.tasks_tsv.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                rows_by_tid[int(r["task_id"])] = r

    seen_seeds: set[int] = set()
    failures: list[str] = []
    passed = 0
    for p in paths:
        doc = json.loads(p.read_text(encoding="utf-8"))
        tid = int(doc.get("task_id", -1))
        if args.only_task_id is not None and tid != int(args.only_task_id):
            continue
        ok, reasons = check_d1_uniform_receipt(
            doc,
            seen_seeds=seen_seeds,
            expected_row=rows_by_tid.get(tid),
            verify_run_dir=bool(args.verify_run_dir),
        )
        if ok:
            passed += 1
        else:
            failures.append(f"{p.name}: {','.join(reasons)}")

    print(f"checked={passed + len(failures)} passed={passed} failed={len(failures)}")
    for f in failures[:15]:
        print(f"  FAIL: {f}", file=sys.stderr)
    return 0 if (not failures and passed >= int(args.min_count)) else 1


if __name__ == "__main__":
    raise SystemExit(main())
