#!/usr/bin/env python3
"""Two-sided content acceptance checker for ACT21 minimax dual-isoform GPU workloads.

Validates:
  --mode qm     (2 receipts: MACE-POLAR-1M float64 & UMA FP32 across 8 cutouts, 500/505 A half-cell leakage <= 0.05 kcal/mol,
                 integer closed-shell charges, LOWO Delta^(3)(P,L,W_i), non-g0/g1/m0 host, single-core CPU fair-share, Guard-8 GPU-h)
  --mode arm_a  (6 receipts: 6,875 cycles & DCD frames = 27.50 ns, zero ghost water leaks, water conservation, Kabsch det=+1,
                 |net_charge_e| <= 0.02, k_CA == 0.0, gamma_wat == 1.0, cone_deg == 52.0, k_packed == 6 == cpus_requested,
                 non-g0/g1 host, Guard-8 packed_gpu_hours)
  --mode arm_b  (6 receipts: 12,500,000 steps & 6,250 DCD frames = 25.00 ns, hydration_state == "spo_hydrated",
                 t0_wa1_wa2_occ == 1.0, Kabsch det=+1, |net_charge_e| <= 0.02, k_CA == 0.0, non-g0/g1 host, Guard-8 packed_gpu_hours)
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
from typing import Any


EXCLUDED_SM75_HOSTS: set[str] = {"g0", "g1"}
EXCLUDED_QM_HOSTS: set[str] = {"g0", "g1", "m0"}
VALID_ARM_B_HOSTS: set[str] = {"lemnos", "m0", "j0", "j1", "h0", "h1", "i0", "i1", "k0", "k1", "k2", "l0"}
EXPECTED_QM_POSES_8: set[str] = {
    "CRY1_ITBM_13188",
    "CRY1_ITBM_15966",
    "CRY1_ITBM_18453",
    "CRY1_KL001",
    "CRY2_ITBM_13188",
    "CRY2_ITBM_15966",
    "CRY2_ITBM_18453",
    "CRY2_SHP656",
}
DISPLACED_TOL_KCAL: float = 0.05


def _is_finite_float(val: Any) -> bool:
    if isinstance(val, bool) or val is None:
        return False
    try:
        fval = float(val)
    except (TypeError, ValueError):
        return False
    return math.isfinite(fval)


def evaluate_qm_receipt(doc: dict[str, Any], expected_task_id: int | None = None) -> tuple[bool, list[str]]:
    """Validate content, 500/505 A half-cell referencing, LOWO water profiles, and fair-share metadata of one QM receipt."""
    reasons: list[str] = []
    if doc.get("status") != "completed":
        reasons.append("status_not_completed")

    tid = doc.get("task_id")
    if isinstance(tid, bool) or not isinstance(tid, int) or tid not in (0, 1):
        reasons.append(f"invalid_qm_task_id_{tid}")
    elif expected_task_id is not None and tid != int(expected_task_id):
        reasons.append(f"task_id_mismatch_{tid}_vs_{expected_task_id}")

    kind = doc.get("kind")
    dtype = doc.get("dtype")
    if tid == 0 and kind != "qm_mace_polar":
        reasons.append(f"task0_wrong_kind_{kind}")
    if tid == 1 and kind != "qm_uma":
        reasons.append(f"task1_wrong_kind_{kind}")
    if kind == "qm_mace_polar":
        if dtype != "float64":
            reasons.append(f"mace_polar_not_float64_{dtype}")
    elif kind == "qm_uma":
        if dtype not in ("float32", "float64"):
            reasons.append(f"invalid_uma_dtype_{dtype}")
    else:
        reasons.append(f"unknown_qm_kind_{kind}")

    host = str(doc.get("host", "")).split(".")[0].strip().lower()
    if not host or host in EXCLUDED_QM_HOSTS:
        reasons.append(f"excluded_or_missing_qm_host_{host}")

    if int(doc.get("cpus_requested", -1)) != 1:
        reasons.append(f"idle_cpus_on_single_core_qm_{doc.get('cpus_requested')}")
    if int(doc.get("omp_num_threads", 0)) != 1:
        reasons.append("non_unit_omp_threads")

    wall_s = float(doc.get("wall_seconds", -1.0)) if _is_finite_float(doc.get("wall_seconds")) else -1.0
    gpu_h = float(doc.get("gpu_hours", -1.0)) if _is_finite_float(doc.get("gpu_hours")) else -1.0
    gres_gpu = int(doc.get("gres_gpu", -1)) if isinstance(doc.get("gres_gpu"), int) and not isinstance(doc.get("gres_gpu"), bool) else -1
    if wall_s <= 0.0:
        reasons.append("invalid_wall_seconds")
    if gres_gpu != 1 or gpu_h <= 0.0:
        reasons.append("invalid_gpu_hours_or_gres")
    elif wall_s > 0.0 and abs(gpu_h - (wall_s / 3600.0)) > 1.0e-3:
        reasons.append("unreconciled_guard8_gpu_hours")

    disp = doc.get("displaced_controls")
    if not isinstance(disp, list) or len(disp) != 8:
        reasons.append(f"expected_8_displaced_controls_got_{len(disp) if isinstance(disp, list) else 'none'}")
    else:
        for idx, drow in enumerate(disp):
            edisp = drow.get("eint_displaced_100A_kcal")
            if not _is_finite_float(edisp):
                reasons.append(f"nonfinite_displaced_energy_{idx}")
            elif abs(float(edisp)) > DISPLACED_TOL_KCAL:
                reasons.append(f"displaced_500_505a_leak_gt_0p05_{edisp}")
            if not _is_finite_float(drow.get("raw_fragment_qeq_offset_500A_kcal")):
                reasons.append(f"nonfinite_qeq_offset_500a_{idx}")
            if float(drow.get("r1_displaced_A", 0.0)) != 500.0 or float(drow.get("r2_displaced_A", 0.0)) != 505.0:
                reasons.append(f"wrong_asymptotic_radii_{idx}")

    lowo = doc.get("lowo_profiles")
    if not isinstance(lowo, list) or len(lowo) == 0:
        reasons.append("empty_lowo_profiles")
    else:
        for idx, wrow in enumerate(lowo):
            for col in ("lowo_kcal", "delta2_lig_water_kcal", "delta3_kcal"):
                if not _is_finite_float(wrow.get(col)):
                    reasons.append(f"nonfinite_lowo_{col}_{idx}")

    poses = doc.get("pose_energies")
    if not isinstance(poses, list) or len(poses) != 8:
        reasons.append(f"expected_8_pose_energies_got_{len(poses) if isinstance(poses, list) else 'none'}")
    else:
        seen_cxs: set[str] = set()
        for idx, prow in enumerate(poses):
            cx_id = str(prow.get("complex_id", ""))
            seen_cxs.add(cx_id)
            for ecol in ("eint_wet_kcal", "eint_dry_kcal", "water_stabilization_kcal", "sum_delta3_kcal"):
                if not _is_finite_float(prow.get(ecol)):
                    reasons.append(f"nonfinite_pose_{ecol}_{cx_id or idx}")
            pq = prow.get("prot_charge_e")
            lq = prow.get("lig_charge_e")
            tq = prow.get("total_charge_e")
            zsum = prow.get("total_z_sum")
            if not all(isinstance(v, int) and not isinstance(v, bool) for v in (pq, lq, tq, zsum)):
                reasons.append(f"non_integer_charges_{cx_id or idx}")
            else:
                if int(tq) != int(pq) + int(lq):
                    reasons.append(f"charge_sum_mismatch_{cx_id or idx}")
                if (int(zsum) - int(tq)) % 2 != 0:
                    reasons.append(f"odd_electron_count_{cx_id or idx}")
        if seen_cxs != EXPECTED_QM_POSES_8:
            reasons.append("missing_expected_qm_complexes")

    return len(reasons) == 0, reasons


def evaluate_arm_a_receipt(doc: dict[str, Any], expected_task_id: int | None = None) -> tuple[bool, list[str]]:
    """Validate content, 27.50 ns (6,875 cycles) schedule, K=6 fair-share packing, and physics checks of one Arm A receipt."""
    reasons: list[str] = []
    if doc.get("status") != "completed":
        reasons.append("status_not_completed")
    if doc.get("arm") != "arm_a_27p5ns_spo_gcmc_md":
        reasons.append("wrong_arm_tag")

    tid = doc.get("task_id")
    if isinstance(tid, bool) or not isinstance(tid, int) or not (0 <= tid < 6):
        reasons.append(f"invalid_task_id_{tid}")
    elif expected_task_id is not None and tid != int(expected_task_id):
        reasons.append(f"task_id_mismatch_{tid}_vs_{expected_task_id}")

    host = str(doc.get("host", "")).split(".")[0].strip().lower()
    if not host or host in EXCLUDED_SM75_HOSTS:
        reasons.append(f"excluded_or_missing_host_{host}")

    k_pack = int(doc.get("k_packed_workers", 0))
    cpus_req = int(doc.get("cpus_requested_for_pack", -1))
    if k_pack != 6 or cpus_req != 6:
        reasons.append(f"idle_or_mismatched_packed_cpus_{cpus_req}_vs_{k_pack}")
    if int(doc.get("omp_num_threads", 0)) != 1:
        reasons.append("non_unit_omp_threads")

    if abs(float(doc.get("backbone_k_kj_mol_nm2", -1.0))) > 1.0e-9:
        reasons.append("nonzero_ca_restraint")
    if abs(float(doc.get("gamma_wat", -1.0)) - 1.0) > 1.0e-6:
        reasons.append("gamma_wat_not_1p0")
    if abs(float(doc.get("cone_deg", -1.0)) - 52.0) > 1.0e-6:
        reasons.append("cone_deg_not_52")
    if not bool(doc.get("delete_initial_waters", False)):
        reasons.append("initial_sphere_not_emptied")

    net_q = float(doc.get("net_charge_e", 99.0)) if _is_finite_float(doc.get("net_charge_e")) else 99.0
    if abs(net_q) > 0.02:
        reasons.append(f"non_neutral_charge_{net_q}")

    wall_s = float(doc.get("wall_seconds", -1.0)) if _is_finite_float(doc.get("wall_seconds")) else -1.0
    gpu_h = float(doc.get("packed_gpu_hours", -1.0)) if _is_finite_float(doc.get("packed_gpu_hours")) else -1.0
    if wall_s <= 0.0:
        reasons.append("invalid_wall_seconds")
    if gpu_h <= 0.0:
        reasons.append("invalid_packed_gpu_hours")
    elif k_pack == 6 and wall_s > 0.0 and abs(gpu_h - (wall_s / 3600.0) / 6.0) > 1.0e-3:
        reasons.append("unreconciled_guard8_packed_gpu_hours")

    if int(doc.get("expected_cycles", -1)) != 6875 or int(doc.get("completed_cycles", -2)) != 6875:
        reasons.append("incomplete_27p5ns_cycles")
    if int(doc.get("n_dcd_frames", 0)) != 6875:
        reasons.append("truncated_or_mismatched_6875_dcd_frames")
    if int(doc.get("zero_interaction_waters", -1)) != 0:
        reasons.append("ghost_water_leak")
    if int(doc.get("expected_physical_waters", -1)) != int(doc.get("saved_physical_waters", -2)):
        reasons.append("water_conservation_fail")
    if int(doc.get("kabsch_det_plus1_ok", 0)) != 1:
        reasons.append("improper_kabsch_rotation")
    if int(doc.get("box_vectors_present_ok", 0)) != 1:
        reasons.append("missing_box_vectors")
    if int(doc.get("final_state_xml_ok", 0)) != 1:
        reasons.append("missing_final_state_xml")
    if int(doc.get("protein_whole_ok", 0)) != 1:
        reasons.append("split_protein_pbc")

    for key in (
        "post_t0_mean_waters",
        "wa1_occupancy",
        "wa2_occupancy",
        "w01_w02_anchor_occupancy",
        "ligand_heavy_rmsd_A",
        "permuted_ligand_heavy_rmsd_A",
        "pocket_ca_rmsd_A",
        "trp_lid_chi1_sd_deg",
    ):
        if not _is_finite_float(doc.get(key)):
            reasons.append(f"nonfinite_{key}")

    return len(reasons) == 0, reasons


def evaluate_arm_b_receipt(doc: dict[str, Any], expected_task_id: int | None = None) -> tuple[bool, list[str]]:
    """Validate content, 25.00 ns (12,500,000 steps / 6,250 frames) schedule, spo_hydrated start, and Guard-8 GPU-h of Arm B."""
    reasons: list[str] = []
    if doc.get("status") != "completed":
        reasons.append("status_not_completed")
    if doc.get("arm") != "arm_b_25ns_lemnos_gb10_md":
        reasons.append("wrong_arm_tag")

    tid = doc.get("task_id")
    if isinstance(tid, bool) or not isinstance(tid, int) or not (0 <= tid < 6):
        reasons.append(f"invalid_task_id_{tid}")
    elif expected_task_id is not None and tid != int(expected_task_id):
        reasons.append(f"task_id_mismatch_{tid}_vs_{expected_task_id}")

    host = str(doc.get("host", "")).split(".")[0].strip().lower()
    if not host or host in EXCLUDED_SM75_HOSTS or host not in VALID_ARM_B_HOSTS:
        reasons.append(f"excluded_or_unexpected_host_{host}")

    k_pack = int(doc.get("k_packed_workers", 0))
    if k_pack != 6:
        reasons.append(f"expected_k_packed_6_got_{k_pack}")
    if int(doc.get("omp_num_threads", 0)) != 1:
        reasons.append("non_unit_omp_threads")
    if abs(float(doc.get("backbone_k_kj_mol_nm2", -1.0))) > 1.0e-9:
        reasons.append("nonzero_ca_restraint")

    net_q = float(doc.get("net_charge_e", 99.0)) if _is_finite_float(doc.get("net_charge_e")) else 99.0
    if abs(net_q) > 0.02:
        reasons.append(f"non_neutral_charge_{net_q}")

    if str(doc.get("hydration_state", "")) != "spo_hydrated":
        reasons.append(f"unexpected_hydration_state_{doc.get('hydration_state')}")
    t0_occ = float(doc.get("t0_wa1_wa2_occ", -1.0)) if _is_finite_float(doc.get("t0_wa1_wa2_occ")) else -1.0
    if abs(t0_occ - 1.0) > 1.0e-6:
        reasons.append(f"spo_hydrated_missing_t0_wa1_wa2_{t0_occ}")

    wall_s = float(doc.get("wall_seconds", -1.0)) if _is_finite_float(doc.get("wall_seconds")) else -1.0
    gpu_h = float(doc.get("packed_gpu_hours", -1.0)) if _is_finite_float(doc.get("packed_gpu_hours")) else -1.0
    if wall_s <= 0.0:
        reasons.append("invalid_wall_seconds")
    if gpu_h <= 0.0:
        reasons.append("invalid_packed_gpu_hours")
    elif k_pack == 6 and wall_s > 0.0 and abs(gpu_h - (wall_s / 3600.0) / 6.0) > 1.0e-3:
        reasons.append("unreconciled_guard8_packed_gpu_hours")

    if int(doc.get("expected_steps", -1)) != 12500000 or int(doc.get("completed_steps", -2)) != 12500000:
        reasons.append("incomplete_25ns_steps")
    if int(doc.get("n_dcd_frames", 0)) != 6250:
        reasons.append("truncated_or_mismatched_6250_dcd_frames")
    if int(doc.get("kabsch_det_plus1_ok", 0)) != 1:
        reasons.append("improper_kabsch_rotation")
    if int(doc.get("box_vectors_present_ok", 0)) != 1:
        reasons.append("missing_box_vectors")
    if int(doc.get("final_state_xml_ok", 0)) != 1:
        reasons.append("missing_final_state_xml")
    if int(doc.get("protein_whole_ok", 0)) != 1:
        reasons.append("split_protein_pbc")

    for key in (
        "post_t0_mean_waters",
        "wa1_occupancy",
        "wa2_occupancy",
        "w01_w02_anchor_occupancy",
        "ligand_heavy_rmsd_A",
        "permuted_ligand_heavy_rmsd_A",
        "pocket_ca_rmsd_A",
        "trp_lid_chi1_sd_deg",
    ):
        if not _is_finite_float(doc.get(key)):
            reasons.append(f"nonfinite_{key}")

    return len(reasons) == 0, reasons


def _make_clean_qm_fixture(task_id: int) -> dict[str, Any]:
    kind = "qm_mace_polar" if task_id == 0 else "qm_uma"
    dtype = "float64" if task_id == 0 else "float32"
    cxs = sorted(EXPECTED_QM_POSES_8)
    return {
        "status": "completed",
        "task_id": task_id,
        "kind": kind,
        "dtype": dtype,
        "host": "j0.thira.r-ccs27.riken.jp",
        "cpus_requested": 1,
        "omp_num_threads": 1,
        "wall_seconds": 360.0,
        "gres_gpu": 1,
        "gpu_hours": 0.1,
        "displaced_controls": [
            {
                "qm_control_id": f"{kind}_{cx}",
                "complex_id": cx,
                "r1_displaced_A": 500.0,
                "r2_displaced_A": 505.0,
                "eint_displaced_100A_kcal": 0.0003,
                "raw_fragment_qeq_offset_500A_kcal": -0.512,
                "displaced_zero_ok": 1,
            }
            for cx in cxs
        ],
        "lowo_profiles": [
            {
                "complex_id": "CRY1_ITBM_13188",
                "water_index": 0,
                "d_lig_A": 2.85,
                "lowo_kcal": -3.12,
                "delta2_lig_water_kcal": -1.94,
                "delta3_kcal": -1.18,
            }
        ],
        "pose_energies": [
            {
                "complex_id": cx,
                "compound_id": cx.split("_", 1)[1],
                "isoform": cx.split("_", 1)[0],
                "structure_id": "cry1_7dli" if cx.startswith("CRY1_") else "cry2_7v8z",
                "prot_charge_e": -1,
                "lig_charge_e": (1 if "13188" in cx else 0),
                "total_charge_e": (0 if "13188" in cx else -1),
                "total_z_sum": (1460 if "13188" in cx else 1459),
                "eint_wet_kcal": -38.4,
                "eint_dry_kcal": -34.1,
                "water_stabilization_kcal": -4.3,
                "sum_delta3_kcal": -1.8,
            }
            for cx in cxs
        ],
    }


def _make_clean_arm_a_fixture(task_id: int, host: str = "m0.thira.r-ccs27.riken.jp") -> dict[str, Any]:
    return {
        "status": "completed",
        "arm": "arm_a_27p5ns_spo_gcmc_md",
        "task_id": task_id,
        "host": host,
        "k_packed_workers": 6,
        "cpus_requested_for_pack": 6,
        "omp_num_threads": 1,
        "backbone_k_kj_mol_nm2": 0.0,
        "gamma_wat": 1.0,
        "cone_deg": 52.0,
        "delete_initial_waters": True,
        "net_charge_e": 0.0,
        "wall_seconds": 36000.0,
        "packed_gpu_hours": round(10.0 / 6.0, 6),
        "expected_cycles": 6875,
        "completed_cycles": 6875,
        "n_dcd_frames": 6875,
        "zero_interaction_waters": 0,
        "expected_physical_waters": 19500,
        "saved_physical_waters": 19500,
        "kabsch_det_plus1_ok": 1,
        "box_vectors_present_ok": 1,
        "final_state_xml_ok": 1,
        "protein_whole_ok": 1,
        "post_t0_mean_waters": 34.2,
        "wa1_occupancy": 0.91,
        "wa2_occupancy": 0.89,
        "w01_w02_anchor_occupancy": 0.90,
        "ligand_heavy_rmsd_A": 1.42,
        "permuted_ligand_heavy_rmsd_A": 5.38,
        "pocket_ca_rmsd_A": 0.95,
        "trp_lid_chi1_sd_deg": 8.4,
    }


def _make_clean_arm_b_fixture(task_id: int) -> dict[str, Any]:
    return {
        "status": "completed",
        "arm": "arm_b_25ns_lemnos_gb10_md",
        "task_id": task_id,
        "host": "lemnos.r-ccs27.riken.jp",
        "k_packed_workers": 6,
        "omp_num_threads": 1,
        "backbone_k_kj_mol_nm2": 0.0,
        "net_charge_e": 0.0,
        "hydration_state": "spo_hydrated",
        "t0_wa1_wa2_occ": 1.0,
        "wall_seconds": 14400.0,
        "packed_gpu_hours": round(4.0 / 6.0, 6),
        "expected_steps": 12500000,
        "completed_steps": 12500000,
        "n_dcd_frames": 6250,
        "kabsch_det_plus1_ok": 1,
        "box_vectors_present_ok": 1,
        "final_state_xml_ok": 1,
        "protein_whole_ok": 1,
        "post_t0_mean_waters": 33.8,
        "wa1_occupancy": 0.94,
        "wa2_occupancy": 0.92,
        "w01_w02_anchor_occupancy": 0.93,
        "ligand_heavy_rmsd_A": 1.36,
        "permuted_ligand_heavy_rmsd_A": 5.41,
        "pocket_ca_rmsd_A": 0.91,
        "trp_lid_chi1_sd_deg": 7.9,
    }


def build_two_sided_fixtures() -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Return 8 clean receipts (2 QM + 3 Arm A + 3 Arm B) and 8 planted-corrupt receipts."""
    clean_rows: list[dict[str, Any]] = []
    for tid in (0, 1):
        dq = _make_clean_qm_fixture(tid)
        ok, reasons = evaluate_qm_receipt(dq, expected_task_id=tid)
        clean_rows.append({"fixture_id": f"clean_qm_{tid}", "mode": "qm", "accepted_ok": int(ok), "reasons": ";".join(reasons)})
    for tid, host in ((0, "m0"), (1, "j0"), (3, "k1")):
        da = _make_clean_arm_a_fixture(tid, host=host)
        ok, reasons = evaluate_arm_a_receipt(da, expected_task_id=tid)
        clean_rows.append({"fixture_id": f"clean_arm_a_{tid}", "mode": "arm_a", "accepted_ok": int(ok), "reasons": ";".join(reasons)})
    for tid in (0, 2, 4):
        db = _make_clean_arm_b_fixture(tid)
        ok, reasons = evaluate_arm_b_receipt(db, expected_task_id=tid)
        clean_rows.append({"fixture_id": f"clean_arm_b_{tid}", "mode": "arm_b", "accepted_ok": int(ok), "reasons": ";".join(reasons)})

    # 8 planted-corrupt fixtures covering every failure mode
    corrupt_rows: list[dict[str, Any]] = []

    c1 = _make_clean_arm_a_fixture(0, host="g0")
    ok1, r1 = evaluate_arm_a_receipt(c1, expected_task_id=0)
    corrupt_rows.append({"fixture_id": "corrupt_g0_host", "mode": "arm_a", "falsely_accepted": int(ok1), "reasons": ";".join(r1)})

    c2 = _make_clean_arm_a_fixture(1)
    c2["cpus_requested_for_pack"] = 12
    ok2, r2 = evaluate_arm_a_receipt(c2, expected_task_id=1)
    corrupt_rows.append({"fixture_id": "corrupt_idle_cpus", "mode": "arm_a", "falsely_accepted": int(ok2), "reasons": ";".join(r2)})

    c3 = _make_clean_qm_fixture(0)
    c3["displaced_controls"][0]["eint_displaced_100A_kcal"] = 0.312
    ok3, r3 = evaluate_qm_receipt(c3, expected_task_id=0)
    corrupt_rows.append({"fixture_id": "corrupt_500a_qeq_leak", "mode": "qm", "falsely_accepted": int(ok3), "reasons": ";".join(r3)})

    c4 = _make_clean_arm_a_fixture(2)
    c4["zero_interaction_waters"] = 2
    ok4, r4 = evaluate_arm_a_receipt(c4, expected_task_id=2)
    corrupt_rows.append({"fixture_id": "corrupt_ghost_leak", "mode": "arm_a", "falsely_accepted": int(ok4), "reasons": ";".join(r4)})

    c5 = _make_clean_arm_a_fixture(3)
    c5["kabsch_det_plus1_ok"] = 0
    ok5, r5 = evaluate_arm_a_receipt(c5, expected_task_id=3)
    corrupt_rows.append({"fixture_id": "corrupt_improper_kabsch", "mode": "arm_a", "falsely_accepted": int(ok5), "reasons": ";".join(r5)})

    c6 = _make_clean_arm_a_fixture(4)
    c6["n_dcd_frames"] = 1250
    ok6, r6 = evaluate_arm_a_receipt(c6, expected_task_id=4)
    corrupt_rows.append({"fixture_id": "corrupt_truncated_27p5ns_frames", "mode": "arm_a", "falsely_accepted": int(ok6), "reasons": ";".join(r6)})

    c7 = _make_clean_arm_b_fixture(1)
    c7["net_charge_e"] = 0.45
    ok7, r7 = evaluate_arm_b_receipt(c7, expected_task_id=1)
    corrupt_rows.append({"fixture_id": "corrupt_non_neutral_charge", "mode": "arm_b", "falsely_accepted": int(ok7), "reasons": ";".join(r7)})

    c8 = _make_clean_arm_b_fixture(2)
    c8["packed_gpu_hours"] = 9.5
    ok8, r8 = evaluate_arm_b_receipt(c8, expected_task_id=2)
    corrupt_rows.append({"fixture_id": "corrupt_guard8_gpu_hours", "mode": "arm_b", "falsely_accepted": int(ok8), "reasons": ";".join(r8)})

    return clean_rows, corrupt_rows


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=("qm", "arm_a", "arm_b"), required=True)
    ap.add_argument("--receipts-dir", type=Path, default=None)
    ap.add_argument("--expected-count", type=int, default=None)
    ap.add_argument("--single-receipt", type=Path, default=None)
    ap.add_argument("--expected-task-id", type=int, default=None)
    args = ap.parse_args(argv)

    eval_fn = {
        "qm": evaluate_qm_receipt,
        "arm_a": evaluate_arm_a_receipt,
        "arm_b": evaluate_arm_b_receipt,
    }[args.mode]

    if args.single_receipt is not None:
        if not args.single_receipt.is_file():
            print(f"FAIL: missing {args.single_receipt}", file=sys.stderr)
            return 1
        doc = json.loads(args.single_receipt.read_text(encoding="utf-8"))
        ok, reasons = eval_fn(doc, expected_task_id=args.expected_task_id)
        if not ok:
            print(f"FAIL {args.single_receipt}: {','.join(reasons)}", file=sys.stderr)
            return 1
        print(f"OK: {args.single_receipt} passed {args.mode} content verification.")
        return 0

    if args.receipts_dir is None:
        raise ValueError("--receipts-dir or --single-receipt is required")

    default_counts = {"qm": 2, "arm_a": 6, "arm_b": 6}
    exp_n = int(args.expected_count) if args.expected_count is not None else default_counts[args.mode]
    prefix = "qm_task_" if args.mode == "qm" else "task_"

    bad = 0
    for tid in range(exp_n):
        rp = args.receipts_dir / f"{prefix}{tid:02d}.result.json"
        if not rp.is_file():
            print(f"FAIL {prefix}{tid:02d}: missing {rp}", file=sys.stderr)
            bad += 1
            continue
        try:
            doc = json.loads(rp.read_text(encoding="utf-8"))
        except Exception as exc:  # noqa: BLE001
            print(f"FAIL {prefix}{tid:02d}: unreadable_json ({exc})", file=sys.stderr)
            bad += 1
            continue
        ok, reasons = eval_fn(doc, expected_task_id=tid)
        if not ok:
            print(f"FAIL {prefix}{tid:02d}: {','.join(reasons)}", file=sys.stderr)
            bad += 1

    if bad > 0:
        return 1
    print(f"OK: all {exp_n} {args.mode} receipts passed content verification.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
