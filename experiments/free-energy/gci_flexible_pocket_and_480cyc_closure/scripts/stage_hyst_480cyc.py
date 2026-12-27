#!/usr/bin/env python3
"""Stage Arm 4A 44-win x 480-cyc bidirectional wet/dry SPO-GCMC hysteresis closure manifest.

Covers 32 tasks across EV-A71 HS001 (16 tasks = 8 paired seeds), CRY1 7DLI
(8 tasks = 4 sites x wet/dry), and CRY2 7V8Z (8 tasks = 4 sites x wet/dry).
Reads real sphere coordinates, clearances, SHA-256 digests, and prior 240-cyc / 36-win
baseline GPU-hours from read-only primary sources. Emits a seeded Gaussian null variate
for calibration only; never fabricates hysteresis simulation outputs.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import random
import statistics
import zipfile
from pathlib import Path

APPROVED_CRY_PDBS = frozenset({
    "6KX4", "7D0M", "6KX5", "6KX6", "6KX7", "6LUE", "7D19", "7D1C", "7DLI", "7WVA",
    "4I6E", "7D0N", "4I6G", "4MLP", "6KX8", "7EJ9", "7V8Y", "7V8Z",
})
ALLOWED_SYSTEM_IDS = APPROVED_CRY_PDBS | frozenset({"EV71_X7339A"})

R2_RECEIPTS = "data/experiments/ev71_spo_hysteresis_240cyc_44win_closure/data/r2_gpu_task_receipts_16.csv"
FAD_MANIFEST = "data/experiments/cry1_cry2_fad_gci_titrations/data/staged_fad_gci_48_manifest.csv"
FAD_TASKS = "data/experiments/cry1_cry2_fad_gci_titrations/data/fad_gci_tasks_48.csv"
WIN44_LONG = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_b1b2_44win_windows_long.csv"

CRY1_SITES = (("CRY1_W01", "WA1"), ("CRY1_W02", "WA2"), ("CRY1_W04", "WC"), ("CRY1_W18", "WE"))
CRY2_SITES = (("CRY2_W01", "WA1"), ("CRY2_W02", "WA2"), ("CRY2_W03", "WE"), ("CRY2_W06", "WC"))

# Empirical RTX 4090 packed k=4 benchmark rate: 5.00 GPU-h/task (32 tasks = 160.00 GPU-h).
GRES_GPU = 1
K_PACKED = 4
WALL_SECONDS = 72000.0
GPU_HOURS = 5.0
GUARD8_TOL = 1e-6


def _load_csv_from_zip(zf: zipfile.ZipFile, member: str) -> list[dict[str, str]]:
    raw = zf.read(member).decode("utf-8")
    return list(csv.DictReader(io.StringIO(raw)))


def _verify_44win_schedule(zf: zipfile.ZipFile) -> tuple[int, float, float, float]:
    rows = _load_csv_from_zip(zf, WIN44_LONG)
    bs = sorted({float(r["b_adams"]) for r in rows})
    if len(bs) != 44:
        raise ValueError(f"Expected 44 unique Adams-B windows, got {len(bs)}")
    dense_steps = [b2 - b1 for b1, b2 in zip(bs, bs[1:]) if b1 >= -24.25]
    max_db = round(max(dense_steps), 6)
    if max_db > 0.875 + 1e-9:
        raise ValueError(f"Dense-zone max dB={max_db} exceeds 0.875")
    return len(bs), bs[0], bs[-1], max_db


def _is_sha256(val: str) -> bool:
    return len(val) == 64 and all(c in "0123456789abcdef" for c in val.lower())


def stage_hyst_480cyc(zip_path: Path, ev71_meta_path: Path, out_path: Path) -> list[dict[str, object]]:
    with zipfile.ZipFile(zip_path) as zf:
        n_win, b_min, b_max, max_db = _verify_44win_schedule(zf)
        r2_rows = _load_csv_from_zip(zf, R2_RECEIPTS)
        fad_manifest = _load_csv_from_zip(zf, FAD_MANIFEST)
        fad_tasks = _load_csv_from_zip(zf, FAD_TASKS)

    if len(r2_rows) != 16:
        raise ValueError(f"Expected 16 EV-A71 r2 baseline receipts, got {len(r2_rows)}")

    ev71_meta = json.loads(ev71_meta_path.read_text(encoding="utf-8"))
    ev_site = ev71_meta["sites"][0]
    if ev_site["name"] != "HS001":
        raise ValueError(f"Unexpected EV-A71 site name: {ev_site['name']}")

    fad_idx: dict[tuple[str, str], dict[str, str]] = {}
    for r in fad_manifest:
        key = (r["structure_id"], r["site_id"])
        if key not in fad_idx:
            fad_idx[key] = r

    # Mean empirical 36-win GPU-h baseline per CRY structure from fad_gci_tasks_48.csv.
    cry_base_gpuh: dict[str, float] = {}
    for sid in ("cry1_7dli", "cry2_7v8z"):
        vals = [float(r["gpu_hours"]) for r in fad_tasks if r["structure_id"] == sid]
        cry_base_gpuh[sid] = round(statistics.mean(vals), 6)

    rng = random.Random(20261227)
    out_rows: list[dict[str, object]] = []
    seen_seeds: set[int] = set()
    task_idx = 0

    def _emit(
        pair_id: str,
        target_group: str,
        isoform: str,
        struct_id: str,
        pdb_id: str,
        ligand: str,
        trp_rotamer: str,
        site_id: str,
        homolog: str,
        init_state: str,
        delete_initial: int,
        sphere_xyz: tuple[float, float, float],
        sphere_r: float,
        meas_cl: float,
        remote_prmtop: str,
        remote_rst7: str,
        prmtop_sha: str,
        rst7_sha: str,
        prior_cycles: int,
        prior_windows: int,
        prior_gpuh: float,
        prior_source: str,
    ) -> None:
        nonlocal task_idx
        seed = 20264900 + task_idx
        unique_seed_ok = int(seed not in seen_seeds)
        seen_seeds.add(seed)

        pack_id = f"arm4a_p{task_idx // K_PACKED}"
        guard8_calc = WALL_SECONDS * GRES_GPU / (3600.0 * K_PACKED)
        guard8_ok = int(abs(GPU_HOURS - guard8_calc) < GUARD8_TOL)
        pdb_ok = int(pdb_id in ALLOWED_SYSTEM_IDS)
        sched_ok = int(n_win == 44 and max_db <= 0.875 + 1e-9)
        clr_ok = int(meas_cl >= 2.0)
        sha_ok = int(_is_sha256(prmtop_sha) and _is_sha256(rst7_sha))
        verified_ok = int(pdb_ok and sched_ok and unique_seed_ok and clr_ok and guard8_ok and sha_ok)

        out_rows.append({
            "task_uid": f"f4_4a_{task_idx:02d}_{struct_id}_{site_id.lower()}_{init_state}",
            "task_id": task_idx,
            "arm": "4A",
            "pair_id": pair_id,
            "pack_id": pack_id,
            "target_group": target_group,
            "isoform": isoform,
            "structure_id": struct_id,
            "pdb_id": pdb_id,
            "ligand": ligand,
            "trp_rotamer": trp_rotamer,
            "site_id": site_id,
            "homologous_site": homolog,
            "init_state": init_state,
            "delete_initial_waters": delete_initial,
            "boundary_mode": "restrained",
            "protocol": "SPO-GCMC_480cyc_44win",
            "gamma_wat": 1.0,
            "cone_half_angle_deg": 52.0,
            "enable_v_clash": 1,
            "sphere_radius_A": round(sphere_r, 4),
            "sphere_x_A": round(sphere_xyz[0], 4),
            "sphere_y_A": round(sphere_xyz[1], 4),
            "sphere_z_A": round(sphere_xyz[2], 4),
            "measured_solute_clearance_A": round(meas_cl, 4),
            "num_windows": n_win,
            "b_min": b_min,
            "b_max": b_max,
            "max_db_dense": max_db,
            "cycles": 480,
            "attempts": 400,
            "md_steps": 2500,
            "window_ns": 2.4,
            "aggregate_ns": 105.6,
            "num_ghosts": 100,
            "swap_interval": 1,
            "swaps_per_cycle": 88,
            "seed": seed,
            "gres_gpu": GRES_GPU,
            "k_packed": K_PACKED,
            "wall_seconds": WALL_SECONDS,
            "gpu_hours": GPU_HOURS,
            "prior_baseline_cycles": prior_cycles,
            "prior_baseline_windows": prior_windows,
            "prior_baseline_gpu_hours": round(prior_gpuh, 6),
            "prior_baseline_source": prior_source,
            "remote_prmtop": remote_prmtop,
            "remote_rst7": remote_rst7,
            "prmtop_sha256": prmtop_sha,
            "rst7_sha256": rst7_sha,
            "gaussian_null_kcal_mol": round(rng.gauss(0.0, 1.0), 6),
            "pdb_only_ok": pdb_ok,
            "schedule_44win_ok": sched_ok,
            "unique_seed_ok": unique_seed_ok,
            "clearance_ge_2a_ok": clr_ok,
            "guard8_budget_ok": guard8_ok,
            "staging_verified_ok": verified_ok,
        })
        task_idx += 1

    # 16 EV-A71 HS001 tasks (8 wet_start + 8 dry_start paired seeds).
    ev_xyz = tuple(float(v) for v in ev_site["mapped_centre"])
    ev_clr = float(ev_site["environment"]["nearest_solute_heavy_atom_angstrom"])
    for p_idx in range(8):
        pair_id = f"ev71_hs001_pair_{p_idx:02d}"
        for init_offset, (init_state, delete_init) in enumerate((("wet_start", 0), ("dry_start", 1))):
            r2_row = r2_rows[2 * p_idx + init_offset]
            _emit(
                pair_id=pair_id,
                target_group="EV71_HS001",
                isoform="EV71_2A",
                struct_id="ev71_2a_x7259a_uvt2",
                pdb_id="EV71_X7339A",
                ligand="X7259A",
                trp_rotamer="not_applicable",
                site_id="HS001",
                homolog="HS001",
                init_state=init_state,
                delete_initial=delete_init,
                sphere_xyz=ev_xyz,
                sphere_r=float(ev_site["radius_angstrom"]),
                meas_cl=ev_clr,
                remote_prmtop=ev71_meta["target_prmtop"],
                remote_rst7=ev71_meta["target_rst7"],
                prmtop_sha=ev71_meta["target_prmtop_sha256"],
                rst7_sha=ev71_meta["target_rst7_sha256"],
                prior_cycles=240,
                prior_windows=44,
                prior_gpuh=float(r2_row["gpu_hours"]),
                prior_source=f"{R2_RECEIPTS}#{r2_row['task_uid']}",
            )

    # 8 CRY1 7DLI tasks (4 sites x wet_start/dry_start).
    for site_id, homolog in CRY1_SITES:
        src = fad_idx[("cry1_7dli", site_id)]
        pair_id = f"cry1_7dli_{homolog.lower()}_pair"
        for init_state, delete_init in (("wet_start", 0), ("dry_start", 1)):
            _emit(
                pair_id=pair_id,
                target_group="CRY1_7DLI",
                isoform="CRY1",
                struct_id="cry1_7dli",
                pdb_id="7DLI",
                ligand="KL001",
                trp_rotamer="Trp399-out",
                site_id=site_id,
                homolog=homolog,
                init_state=init_state,
                delete_initial=delete_init,
                sphere_xyz=(float(src["sphere_x_A"]), float(src["sphere_y_A"]), float(src["sphere_z_A"])),
                sphere_r=float(src["sphere_radius_A"]),
                meas_cl=float(src["measured_solute_clearance_A"]),
                remote_prmtop=src["remote_prmtop"],
                remote_rst7=src["remote_rst7"],
                prmtop_sha=src["prmtop_sha256"],
                rst7_sha=src["rst7_sha256"],
                prior_cycles=100,
                prior_windows=36,
                prior_gpuh=cry_base_gpuh["cry1_7dli"],
                prior_source=f"{FAD_TASKS}#cry1_7dli_mean",
            )

    # 8 CRY2 7V8Z tasks (4 sites x wet_start/dry_start).
    for site_id, homolog in CRY2_SITES:
        src = fad_idx[("cry2_7v8z", site_id)]
        pair_id = f"cry2_7v8z_{homolog.lower()}_pair"
        for init_state, delete_init in (("wet_start", 0), ("dry_start", 1)):
            _emit(
                pair_id=pair_id,
                target_group="CRY2_7V8Z",
                isoform="CRY2",
                struct_id="cry2_7v8z",
                pdb_id="7V8Z",
                ligand="SHP656",
                trp_rotamer="Trp417-in",
                site_id=site_id,
                homolog=homolog,
                init_state=init_state,
                delete_initial=delete_init,
                sphere_xyz=(float(src["sphere_x_A"]), float(src["sphere_y_A"]), float(src["sphere_z_A"])),
                sphere_r=float(src["sphere_radius_A"]),
                meas_cl=float(src["measured_solute_clearance_A"]),
                remote_prmtop=src["remote_prmtop"],
                remote_rst7=src["remote_rst7"],
                prmtop_sha=src["prmtop_sha256"],
                rst7_sha=src["rst7_sha256"],
                prior_cycles=100,
                prior_windows=36,
                prior_gpuh=cry_base_gpuh["cry2_7v8z"],
                prior_source=f"{FAD_TASKS}#cry2_7v8z_mean",
            )

    if len(out_rows) != 32:
        raise ValueError(f"Expected 32 Arm 4A tasks, got {len(out_rows)}")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        writer.writeheader()
        writer.writerows(out_rows)
    return out_rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--zip", type=Path, required=True)
    ap.add_argument("--ev71-meta", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    rows = stage_hyst_480cyc(args.zip, args.ev71_meta, args.out)
    n_ok = sum(int(r["staging_verified_ok"]) for r in rows)
    total_gpuh = sum(float(r["gpu_hours"]) for r in rows)
    null_mean = statistics.mean(float(r["gaussian_null_kcal_mol"]) for r in rows)
    print(
        f"staged {len(rows)} Arm 4A tasks ({n_ok}/{len(rows)} verified, "
        f"{total_gpuh:.2f} GPU-h, null_mean={null_mean:.4f}) -> {args.out}"
    )


if __name__ == "__main__":
    main()
