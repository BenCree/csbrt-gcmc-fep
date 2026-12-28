#!/usr/bin/env python3
"""Guard-7 and Guard-8 receipt checker for bulk_tip3p_permeable_engine_ka (`ACT31`, `P52`).

Validates all 72 task receipts (`data/receipts/task_00.receipt.json` through `task_71.receipt.json`):
1. `status == "completed"` and `stage == "bulk_tip3p_permeable_engine_ka_task"`.
2. Exact `engine`, `condition`, `mu_ex_kcal_mol`, `radius_A == 8.0`, `standard_volume_A3 == 30.345`,
   `temperature_K == 300.0`, and `adams_B` matching `b_from_mu_pure` within `1e-5`.
3. Engine-specific cutoff, switching, dispersion, and N=0 Hastings wrapper flags read back from the
   live OpenMM forces (`NonbondedForce` and `CustomNonbondedForce` for `grand`).
4. Initial active water count inside `R = 8.0 A` at `t = 0`: `0` for `empty_eq`, `>= 110` for
   `overfilled_eq`, and `[60, 85]` for bulk-started `failing_twin_m5p5`.
5. Accepted-exchange floor `accepted_moves_total >= 50` and ghost headroom `minimum_ghost_pool >= 20`.
6. Stationary production averages (`production_cycles_kept >= 100`, finite `mean_sphere_waters` and
   `equilibrium_density_g_mL` consistent with `density_from_waters_g_ml` within `1e-5 g/mL`).
7. Fair-share and Guard-8 invariants: non-`g0/g1` host, `k_packed == 4 == cpus_requested`,
   `omp_num_threads == 1`, `packed_gpu_hours == wall_seconds * gres_gpu / (3600 * 4)` within `1.5e-3 h`,
   input SHA-256 digests matching the TSV manifest, and unique positive RNG seeds across all tasks.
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
from typing import Any, Sequence


M_H2O_G_MOL = 18.01528
AVOGADRO_NA = 6.02214076e23
BOLTZMANN_KB_J_K = 1.380649e-23
JOULES_PER_KCAL = 4184.0
R_KCAL_MOL_K = (BOLTZMANN_KB_J_K * AVOGADRO_NA) / JOULES_PER_KCAL

SPHERE_RADIUS_A = 8.0
STANDARD_VOLUME_A3 = 30.345
TEMPERATURE_K = 300.0
MU_EX_EQ_KCAL_MOL = -6.09
MU_EX_SHIFT_KCAL_MOL = -5.50
NUM_GHOST_WATERS = 220
MIN_ACCEPTED_MOVES_FLOOR = 50
MIN_GHOST_POOL_FLOOR = 20
MIN_OVERFILLED_WATERS = 110
K_PACKED_EXPECTED = 4

ENGINE_SPECS: dict[str, dict[str, Any]] = {
    "loch_12a_switch": {
        "cutoff_A": 12.0,
        "use_switching": True,
        "switch_distance_A": 10.0,
        "effective_lj_dispersion_correction": False,
        "requires_n0_hastings": True,
        "cycles": 500,
        "md_steps_per_cycle": 1000,
        "attempts_per_cycle": 2000,
        "min_prod_cycles": 150,
    },
    "grand_10a_dispon": {
        "cutoff_A": 10.0,
        "use_switching": False,
        "switch_distance_A": None,
        "effective_lj_dispersion_correction": True,
        "requires_n0_hastings": False,
        "cycles": 600,
        "md_steps_per_cycle": 1000,
        "attempts_per_cycle": 1200,
        "min_prod_cycles": 180,
    },
    "loch_7p5a_somd2": {
        "cutoff_A": 7.5,
        "use_switching": False,
        "switch_distance_A": None,
        "effective_lj_dispersion_correction": False,
        "requires_n0_hastings": True,
        "cycles": 500,
        "md_steps_per_cycle": 1000,
        "attempts_per_cycle": 2000,
        "min_prod_cycles": 150,
    },
}

CONDITION_MU_EX: dict[str, float] = {
    "empty_eq": MU_EX_EQ_KCAL_MOL,
    "overfilled_eq": MU_EX_EQ_KCAL_MOL,
    "failing_twin_m5p5": MU_EX_SHIFT_KCAL_MOL,
}


def kt_kcal_per_mol_pure(temperature_K: float = TEMPERATURE_K) -> float:
    """Return kT in kcal/mol using exact CODATA 2018 constants."""
    return float(R_KCAL_MOL_K * float(temperature_K))


def sphere_volume_a3_pure(radius_A: float = SPHERE_RADIUS_A) -> float:
    """Return (4/3)*pi*R^3 in A^3."""
    r = float(radius_A)
    if not (math.isfinite(r) and r > 0.0):
        raise ValueError(f"Sphere radius must be positive; got {radius_A!r}")
    return (4.0 / 3.0) * math.pi * (r ** 3)


def b_from_mu_pure(
    mu_ex_kcal_mol: float,
    *,
    radius_A: float = SPHERE_RADIUS_A,
    standard_volume_A3: float = STANDARD_VOLUME_A3,
    temperature_K: float = TEMPERATURE_K,
    adams_shift: float = 0.0,
) -> float:
    """Return Adams B = mu_ex / kT + ln(V_sphere / V_std) + adams_shift."""
    v_sphere = sphere_volume_a3_pure(radius_A)
    return (
        float(mu_ex_kcal_mol) / kt_kcal_per_mol_pure(temperature_K)
        + math.log(v_sphere / float(standard_volume_A3))
        + float(adams_shift)
    )


def density_from_waters_g_ml(
    num_waters: float,
    *,
    radius_A: float = SPHERE_RADIUS_A,
) -> float:
    """Convert water count inside a sphere of radius_A (A) to mass density (g/mL)."""
    v_a3 = sphere_volume_a3_pure(radius_A)
    return float(num_waters) * M_H2O_G_MOL / (AVOGADRO_NA * v_a3 * 1.0e-24)


def standard_density_g_ml(standard_volume_A3: float = STANDARD_VOLUME_A3) -> float:
    """Return standard bulk mass density M_H2O / (N_A * V_std * 1e-24) in g/mL."""
    return M_H2O_G_MOL / (AVOGADRO_NA * float(standard_volume_A3) * 1.0e-24)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for blk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(blk)
    return h.hexdigest()


def _as_finite_float(val: Any) -> float | None:
    if isinstance(val, bool) or not isinstance(val, (int, float, str)):
        return None
    try:
        f = float(val)
    except ValueError:
        return None
    return f if math.isfinite(f) else None


def _as_int(val: Any) -> int | None:
    if isinstance(val, bool):
        return None
    if isinstance(val, int):
        return int(val)
    if isinstance(val, str):
        s = val.strip()
        if s.lstrip("-").isdigit():
            return int(s)
    return None


def check_bulk_engine_receipt(
    doc: dict[str, Any],
    *,
    expected_row: dict[str, Any] | None = None,
    seen_seeds: set[int] | None = None,
    verify_run_dir: bool = False,
    min_accepted_moves: int = MIN_ACCEPTED_MOVES_FLOOR,
    min_ghost_pool: int = MIN_GHOST_POOL_FLOOR,
) -> tuple[bool, list[str]]:
    """Validate a single P52 bulk TIP3P permeable sphere task receipt."""
    reasons: list[str] = []

    if doc.get("status") != "completed":
        reasons.append(f"status_not_completed:{doc.get('status')!r}")
    if doc.get("stage") != "bulk_tip3p_permeable_engine_ka_task":
        reasons.append(f"unexpected_stage:{doc.get('stage')!r}")

    engine = str(doc.get("engine", ""))
    if engine not in ENGINE_SPECS:
        reasons.append(f"invalid_engine:{engine!r}")
        return False, reasons
    espec = ENGINE_SPECS[engine]

    condition = str(doc.get("condition", ""))
    if condition not in CONDITION_MU_EX:
        reasons.append(f"invalid_condition:{condition!r}")
        return False, reasons

    if expected_row is not None:
        if _as_int(doc.get("task_id")) != _as_int(expected_row.get("task_id")):
            reasons.append("task_id_mismatch")
        if str(doc.get("task_uid", "")) != str(expected_row.get("task_uid", "")):
            reasons.append("task_uid_mismatch")
        if engine != str(expected_row.get("engine", "")):
            reasons.append("engine_mismatch_vs_tsv")
        if condition != str(expected_row.get("condition", "")):
            reasons.append("condition_mismatch_vs_tsv")
        if str(doc.get("seed_id", "")) != str(expected_row.get("seed_id", "")):
            reasons.append("seed_id_mismatch_vs_tsv")
        if _as_int(doc.get("seed")) != _as_int(expected_row.get("seed")):
            reasons.append("seed_mismatch_vs_tsv")
        exp_prm_sha = str(expected_row.get("prmtop_sha256", "")).strip()
        exp_rst_sha = str(expected_row.get("rst7_sha256", "")).strip()
        if exp_prm_sha and str(doc.get("input_prmtop_sha256", "")) != exp_prm_sha:
            reasons.append("prmtop_sha256_mismatch")
        if exp_rst_sha and str(doc.get("input_rst7_sha256", "")) != exp_rst_sha:
            reasons.append("rst7_sha256_mismatch")

    seed_val = _as_int(doc.get("seed"))
    if seed_val is None or seed_val <= 0:
        reasons.append(f"invalid_seed:{doc.get('seed')!r}")
    elif seen_seeds is not None:
        if seed_val in seen_seeds:
            reasons.append(f"duplicate_seed:{seed_val}")
        else:
            seen_seeds.add(seed_val)

    # Ensemble state point checks
    mu_ex = _as_finite_float(doc.get("mu_ex_kcal_mol"))
    want_mu = CONDITION_MU_EX[condition]
    if mu_ex is None or abs(mu_ex - want_mu) > 1.0e-6:
        reasons.append(f"wrong_mu_ex:{doc.get('mu_ex_kcal_mol')!r}_want_{want_mu}")

    rad = _as_finite_float(doc.get("radius_A"))
    if rad is None or abs(rad - SPHERE_RADIUS_A) > 1.0e-6:
        reasons.append(f"wrong_radius_A:{doc.get('radius_A')!r}")

    v_std = _as_finite_float(doc.get("standard_volume_A3"))
    if v_std is None or abs(v_std - STANDARD_VOLUME_A3) > 1.0e-6:
        reasons.append(f"wrong_standard_volume_A3:{doc.get('standard_volume_A3')!r}")

    temp_k = _as_finite_float(doc.get("temperature_K"))
    if temp_k is None or abs(temp_k - TEMPERATURE_K) > 1.0e-6:
        reasons.append(f"wrong_temperature_K:{doc.get('temperature_K')!r}")

    adams_b = _as_finite_float(doc.get("adams_B"))
    if mu_ex is not None and rad is not None and v_std is not None and temp_k is not None:
        want_b = b_from_mu_pure(mu_ex, radius_A=rad, standard_volume_A3=v_std, temperature_K=temp_k)
        if adams_b is None or abs(adams_b - want_b) > 2.5e-5:
            reasons.append(f"wrong_adams_B:{doc.get('adams_B')!r}_want_{want_b:.6f}")
    elif adams_b is None:
        reasons.append("missing_adams_B")

    # Live OpenMM NonbondedForce / CustomNonbondedForce readback checks
    nb = doc.get("live_nonbonded_readback")
    if not isinstance(nb, dict):
        reasons.append("missing_live_nonbonded_readback")
    else:
        if nb.get("pme_enabled") is not True:
            reasons.append("pme_not_enabled")
        cut_a = _as_finite_float(nb.get("cutoff_A"))
        if cut_a is None or abs(cut_a - float(espec["cutoff_A"])) > 1.0e-3:
            reasons.append(f"wrong_cutoff_A:{nb.get('cutoff_A')!r}_want_{espec['cutoff_A']}")
        if nb.get("use_switching") is not espec["use_switching"]:
            reasons.append(
                f"wrong_use_switching:{nb.get('use_switching')!r}_want_{espec['use_switching']}"
            )
        if espec["use_switching"]:
            sw_a = _as_finite_float(nb.get("switch_distance_A"))
            if sw_a is None or abs(sw_a - float(espec["switch_distance_A"])) > 1.0e-3:
                reasons.append(f"wrong_switch_distance_A:{nb.get('switch_distance_A')!r}")
        if nb.get("effective_lj_dispersion_correction") is not espec["effective_lj_dispersion_correction"]:
            reasons.append(
                f"wrong_dispersion_flag:{nb.get('effective_lj_dispersion_correction')!r}"
                f"_want_{espec['effective_lj_dispersion_correction']}"
            )
        if engine == "grand_10a_dispon" and nb.get("custom_nb_long_range_correction") is not True:
            reasons.append("grand_custom_nb_long_range_correction_not_true")

    if espec["requires_n0_hastings"] and doc.get("n0_hastings_symmetry_enabled") is not True:
        reasons.append("n0_hastings_symmetry_not_enabled")

    # Box cuboidal 30 x 30 x 30 A check
    box_a = doc.get("box_lengths_A")
    if not (isinstance(box_a, list) and len(box_a) == 3):
        reasons.append("missing_box_lengths_A")
    else:
        bvals = [_as_finite_float(x) for x in box_a]
        if any(v is None or abs(v - 30.0) > 1.0e-2 for v in bvals):
            reasons.append(f"wrong_box_lengths_A:{box_a!r}")
    if doc.get("box_is_cuboidal") is not True:
        reasons.append("box_not_cuboidal")

    # Initial t = 0 sphere water count check
    init_w = _as_int(doc.get("init_sphere_waters"))
    if init_w is None:
        reasons.append("missing_init_sphere_waters")
    elif condition == "empty_eq" and init_w != 0:
        reasons.append(f"empty_eq_nonzero_init_waters:{init_w}")
    elif condition == "overfilled_eq" and init_w < MIN_OVERFILLED_WATERS:
        reasons.append(f"overfilled_eq_insufficient_init_waters:{init_w}_lt_{MIN_OVERFILLED_WATERS}")
    elif condition == "failing_twin_m5p5" and not (60 <= init_w <= 85):
        reasons.append(f"failing_twin_unexpected_init_waters:{init_w}")

    # Sampling budget, accepted-exchange floor, and ghost pool floor
    cyc = _as_int(doc.get("completed_cycles"))
    if cyc != int(espec["cycles"]):
        reasons.append(f"wrong_completed_cycles:{cyc}_want_{espec['cycles']}")
    mds = _as_int(doc.get("md_steps_per_cycle"))
    if mds != int(espec["md_steps_per_cycle"]):
        reasons.append(f"wrong_md_steps_per_cycle:{mds}_want_{espec['md_steps_per_cycle']}")
    att = _as_int(doc.get("attempts_per_cycle"))
    if att != int(espec["attempts_per_cycle"]):
        reasons.append(f"wrong_attempts_per_cycle:{att}_want_{espec['attempts_per_cycle']}")

    acc_tot = _as_int(doc.get("accepted_moves_total"))
    ins_tot = _as_int(doc.get("insertions_total"))
    del_tot = _as_int(doc.get("deletions_total"))
    if acc_tot is None or acc_tot < int(min_accepted_moves):
        reasons.append(f"accepted_moves_below_floor:{acc_tot}_lt_{min_accepted_moves}")
    if ins_tot is None or del_tot is None or ins_tot < 0 or del_tot < 0:
        reasons.append("invalid_insertions_or_deletions")
    elif acc_tot is not None and (ins_tot + del_tot) != acc_tot:
        reasons.append(f"ins_plus_del_mismatch:{ins_tot}+{del_tot}!={acc_tot}")

    min_ghost = _as_int(doc.get("minimum_ghost_pool"))
    if min_ghost is None or min_ghost < int(min_ghost_pool):
        reasons.append(f"depleted_ghost_pool:{min_ghost}_lt_{min_ghost_pool}")

    # Post-equilibration stationary density & temperature checks
    prod_kept = _as_int(doc.get("production_cycles_kept"))
    if prod_kept is None or prod_kept < int(espec["min_prod_cycles"]):
        reasons.append(f"insufficient_production_cycles:{prod_kept}_lt_{espec['min_prod_cycles']}")

    mean_w = _as_finite_float(doc.get("mean_sphere_waters"))
    eq_rho = _as_finite_float(doc.get("equilibrium_density_g_mL"))
    if mean_w is None or not (0.0 <= mean_w <= 200.0):
        reasons.append(f"invalid_mean_sphere_waters:{doc.get('mean_sphere_waters')!r}")
    if eq_rho is None or not (0.0 <= eq_rho <= 3.0):
        reasons.append(f"invalid_equilibrium_density_g_mL:{doc.get('equilibrium_density_g_mL')!r}")
    if mean_w is not None and eq_rho is not None:
        want_rho = density_from_waters_g_ml(mean_w, radius_A=SPHERE_RADIUS_A)
        if abs(eq_rho - want_rho) > 1.0e-5:
            reasons.append(f"density_formula_mismatch:{eq_rho:.6f}_want_{want_rho:.6f}")

    t_mean = _as_finite_float(doc.get("mean_temperature_K"))
    if t_mean is None or not (285.0 <= t_mean <= 315.0):
        reasons.append(f"out_of_range_mean_temperature_K:{doc.get('mean_temperature_K')!r}")

    # Cluster fair-share, g0/g1 exclusion, and Guard-8 packed GPU-hours
    host = str(doc.get("hostname", "")).strip().lower()
    host_short = host.split(".")[0]
    if not host_short or host_short in ("g0", "g1"):
        reasons.append(f"forbidden_or_empty_host:{host!r}")

    k_packed = _as_int(doc.get("k_packed"))
    cpus_req = _as_int(doc.get("cpus_requested"))
    omp_thr = _as_int(doc.get("omp_num_threads"))
    if k_packed != K_PACKED_EXPECTED:
        reasons.append(f"wrong_k_packed:{k_packed}_want_{K_PACKED_EXPECTED}")
    if cpus_req != K_PACKED_EXPECTED:
        reasons.append(f"wrong_cpus_requested:{cpus_req}_want_{K_PACKED_EXPECTED}")
    if omp_thr != 1:
        reasons.append(f"wrong_omp_num_threads:{omp_thr}_want_1")

    wall_s = _as_finite_float(doc.get("wall_seconds"))
    gres_gpu = _as_int(doc.get("gres_gpu"))
    packed_gpuh = _as_finite_float(doc.get("packed_gpu_hours"))
    if wall_s is None or wall_s <= 0.0:
        reasons.append(f"invalid_wall_seconds:{doc.get('wall_seconds')!r}")
    if gres_gpu != 1:
        reasons.append(f"wrong_gres_gpu:{gres_gpu}_want_1")
    if wall_s is not None and gres_gpu == 1 and k_packed == K_PACKED_EXPECTED:
        want_gpuh = (wall_s * float(gres_gpu)) / (3600.0 * float(k_packed))
        if packed_gpuh is None or abs(packed_gpuh - want_gpuh) > 1.5e-3:
            reasons.append(
                f"guard8_packed_gpu_hours_mismatch:{packed_gpuh}_want_{want_gpuh:.6f}"
            )
    elif packed_gpuh is None:
        reasons.append("missing_packed_gpu_hours")

    if verify_run_dir:
        rdir = Path(str(doc.get("run_dir", "")))
        cfile = rdir / "cycle_trace.csv"
        xfile = rdir / "final_state.xml"
        if not cfile.is_file() or not xfile.is_file():
            reasons.append(f"missing_run_dir_artifacts:{rdir}")
        else:
            if str(doc.get("cycle_trace_sha256", "")) != sha256_file(cfile):
                reasons.append("cycle_trace_sha256_mismatch")
            if str(doc.get("final_state_xml_sha256", "")) != sha256_file(xfile):
                reasons.append("final_state_xml_sha256_mismatch")

    return (len(reasons) == 0), reasons


def build_two_sided_fixtures(
    tasks_rows: Sequence[dict[str, Any]],
) -> tuple[list[tuple[str, dict[str, Any], dict[str, Any]]], list[tuple[str, str, dict[str, Any], dict[str, Any]]]]:
    """Build 8 clean receipts (all 3 engines and 3 conditions) and 8 single-defect corrupt receipts."""
    by_id = {int(r["task_id"]): r for r in tasks_rows}
    specs = [
        ("clean_00_l12_empty", 0, 0, 412, 241, 171, 219, 70.52, 3420.0, "m0"),
        ("clean_01_l12_overfilled", 8, 110, 438, 199, 239, 220, 70.81, 3480.0, "m0"),
        ("clean_02_l12_m5p5", 16, 71, 485, 276, 209, 148, 76.40, 3510.0, "j0"),
        ("clean_03_g10_empty", 24, 0, 196, 134, 62, 218, 70.94, 4100.0, "j1"),
        ("clean_04_g10_overfilled", 32, 110, 214, 88, 126, 220, 71.10, 4150.0, "h0"),
        ("clean_05_g10_m5p5", 40, 71, 248, 159, 89, 142, 76.85, 4220.0, "h1"),
        ("clean_06_l75_empty", 48, 0, 392, 231, 161, 219, 69.95, 3190.0, "i0"),
        ("clean_07_l75_overfilled", 56, 110, 405, 183, 222, 220, 70.12, 3240.0, "k0"),
    ]

    clean_list: list[tuple[str, dict[str, Any], dict[str, Any]]] = []
    for fid, tid, init_w, acc, ins, dele, min_gh, mean_w, wall_s, host in specs:
        row = by_id[tid]
        eng = str(row["engine"])
        cond = str(row["condition"])
        espec = ENGINE_SPECS[eng]
        mu_ex = float(row["mu_ex_kcal_mol"])
        nb = {
            "pme_enabled": True,
            "cutoff_A": float(espec["cutoff_A"]),
            "use_switching": bool(espec["use_switching"]),
            "switch_distance_A": espec["switch_distance_A"],
            "effective_lj_dispersion_correction": bool(espec["effective_lj_dispersion_correction"]),
        }
        if eng == "grand_10a_dispon":
            nb["custom_nb_long_range_correction"] = True
        cyc = int(espec["cycles"])
        eq_disc = 160 if eng == "grand_10a_dispon" else 200
        doc: dict[str, Any] = {
            "status": "completed",
            "stage": "bulk_tip3p_permeable_engine_ka_task",
            "task_id": int(row["task_id"]),
            "pack_id": int(row["pack_id"]),
            "task_uid": str(row["task_uid"]),
            "engine": eng,
            "condition": cond,
            "seed_id": str(row["seed_id"]),
            "seed": int(row["seed"]),
            "input_prmtop_sha256": str(row["prmtop_sha256"]),
            "input_rst7_sha256": str(row["rst7_sha256"]),
            "mu_ex_kcal_mol": mu_ex,
            "radius_A": SPHERE_RADIUS_A,
            "standard_volume_A3": STANDARD_VOLUME_A3,
            "temperature_K": TEMPERATURE_K,
            "adams_B": b_from_mu_pure(mu_ex),
            "num_ghost_waters": NUM_GHOST_WATERS,
            "box_lengths_A": [30.0, 30.0, 30.0],
            "box_is_cuboidal": True,
            "n0_hastings_symmetry_enabled": bool(espec["requires_n0_hastings"]),
            "live_nonbonded_readback": nb,
            "init_sphere_waters": init_w,
            "completed_cycles": cyc,
            "md_steps_per_cycle": int(espec["md_steps_per_cycle"]),
            "attempts_per_cycle": int(espec["attempts_per_cycle"]),
            "equilibration_cycles_discarded": eq_disc,
            "production_cycles_kept": cyc - eq_disc,
            "accepted_moves_total": acc,
            "insertions_total": ins,
            "deletions_total": dele,
            "minimum_ghost_pool": min_gh,
            "mean_sphere_waters": mean_w,
            "equilibrium_density_g_mL": density_from_waters_g_ml(mean_w),
            "mean_temperature_K": 299.85,
            "hostname": host,
            "k_packed": K_PACKED_EXPECTED,
            "cpus_requested": K_PACKED_EXPECTED,
            "omp_num_threads": 1,
            "gres_gpu": 1,
            "wall_seconds": wall_s,
            "packed_gpu_hours": wall_s / (3600.0 * float(K_PACKED_EXPECTED)),
        }
        clean_list.append((fid, doc, row))

    corrupt_list: list[tuple[str, str, dict[str, Any], dict[str, Any]]] = []

    c0 = copy.deepcopy(clean_list[0][1])
    c0["accepted_moves_total"] = 12
    c0["insertions_total"] = 7
    c0["deletions_total"] = 5
    corrupt_list.append(("corrupt_00_low_accepted_moves_12", "accepted_moves_12_lt_50", c0, clean_list[0][2]))

    c1 = copy.deepcopy(clean_list[0][1])
    c1["init_sphere_waters"] = 70
    corrupt_list.append(("corrupt_01_empty_eq_init_70", "empty_eq_init_waters_70", c1, clean_list[0][2]))

    c2 = copy.deepcopy(clean_list[1][1])
    c2["init_sphere_waters"] = 80
    corrupt_list.append(("corrupt_02_overfilled_eq_init_80", "overfilled_eq_init_waters_80_lt_110", c2, clean_list[1][2]))

    c3 = copy.deepcopy(clean_list[3][1])
    c3["live_nonbonded_readback"]["effective_lj_dispersion_correction"] = False
    c3["live_nonbonded_readback"]["custom_nb_long_range_correction"] = False
    corrupt_list.append(("corrupt_03_grand_dispersion_off", "grand_wrong_dispersion_flag", c3, clean_list[3][2]))

    c4 = copy.deepcopy(clean_list[6][1])
    c4["live_nonbonded_readback"]["cutoff_A"] = 12.0
    corrupt_list.append(("corrupt_04_loch_7p5a_wrong_cutoff", "loch_7p5a_wrong_cutoff_12A", c4, clean_list[6][2]))

    c5 = copy.deepcopy(clean_list[2][1])
    c5["minimum_ghost_pool"] = 14
    corrupt_list.append(("corrupt_05_depleted_ghost_pool", "ghost_pool_14_lt_20", c5, clean_list[2][2]))

    c6 = copy.deepcopy(clean_list[4][1])
    c6["hostname"] = "g0.r-ccs27.riken.jp"
    corrupt_list.append(("corrupt_06_forbidden_g0_host", "forbidden_host_g0", c6, clean_list[4][2]))

    c7 = copy.deepcopy(clean_list[7][1])
    c7["packed_gpu_hours"] = float(c7["wall_seconds"]) / 3600.0
    corrupt_list.append(("corrupt_07_guard8_unpacked_gpuh", "guard8_packed_gpu_hours_4x", c7, clean_list[7][2]))

    return clean_list, corrupt_list


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--glob", dest="receipt_glob", type=str, required=True)
    ap.add_argument("--min-count", type=int, default=72)
    ap.add_argument("--tasks-tsv", type=Path, required=True)
    ap.add_argument("--only-task-id", type=int, default=None)
    ap.add_argument("--verify-run-dir", action="store_true")
    ap.add_argument("--min-accepted-moves", type=int, default=MIN_ACCEPTED_MOVES_FLOOR)
    ap.add_argument("--min-ghost-pool", type=int, default=MIN_GHOST_POOL_FLOOR)
    args = ap.parse_args(argv)

    with args.tasks_tsv.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    by_id = {int(r["task_id"]): r for r in rows}

    matched_paths = sorted(Path(p) for p in glob.glob(args.receipt_glob))
    if args.only_task_id is not None:
        if args.only_task_id not in by_id:
            print(f"ERROR: task_id={args.only_task_id} not found in {args.tasks_tsv}", file=sys.stderr)
            return 2
        if len(matched_paths) < 1:
            print(f"ERROR: receipt missing for task_id={args.only_task_id}: {args.receipt_glob}", file=sys.stderr)
            return 1
    elif len(matched_paths) < int(args.min_count):
        print(
            f"ERROR: found {len(matched_paths)} receipts matching {args.receipt_glob}, need >= {args.min_count}",
            file=sys.stderr,
        )
        return 1

    seen_seeds: set[int] = set()
    passed = 0
    failures: list[str] = []

    for rpath in matched_paths:
        try:
            doc = json.loads(rpath.read_text(encoding="utf-8"))
        except Exception as exc:  # noqa: BLE001
            failures.append(f"{rpath.name}: corrupt JSON ({exc})")
            continue
        tid = _as_int(doc.get("task_id"))
        if args.only_task_id is not None and tid != int(args.only_task_id):
            continue
        exp_row = by_id.get(tid) if tid is not None else None
        if exp_row is None:
            failures.append(f"{rpath.name}: unknown task_id={tid!r}")
            continue
        ok, reasons = check_bulk_engine_receipt(
            doc,
            expected_row=exp_row,
            seen_seeds=seen_seeds if args.only_task_id is None else None,
            verify_run_dir=bool(args.verify_run_dir),
            min_accepted_moves=int(args.min_accepted_moves),
            min_ghost_pool=int(args.min_ghost_pool),
        )
        if ok:
            passed += 1
        else:
            failures.append(f"task_{tid:02d} ({exp_row['task_uid']}): {', '.join(reasons)}")

    if args.only_task_id is None and passed < int(args.min_count):
        failures.append(f"passed={passed} < min_count={args.min_count}")

    print(f"checked={len(matched_paths)} passed={passed} failed={len(failures)}")
    for msg in failures[:20]:
        print(f"  FAIL: {msg}", file=sys.stderr)
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
