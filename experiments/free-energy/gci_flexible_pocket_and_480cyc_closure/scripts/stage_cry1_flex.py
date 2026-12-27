#!/usr/bin/env python3
"""Stage Arm 4B CRY1 flexible-Trp399 vs rigid-pocket 44-win x 100-cyc GCI REX manifest.

Reads real deposited PDB-only CRY1 sites, sphere coordinates, clearances, Adams-B
44-window schedule, and SHA-256 input digests directly from the read-only primary
deliverable archive. Never fabricates simulation outputs.
"""
from __future__ import annotations

import argparse
import csv
import io
import zipfile
from pathlib import Path

APPROVED_PDBS = frozenset({
    "6KX4", "7D0M", "6KX5", "6KX6", "6KX7", "6LUE", "7D19", "7D1C", "7DLI", "7WVA",
    "4I6E", "7D0N", "4I6G", "4MLP", "6KX8", "7EJ9", "7V8Y", "7V8Z",
})

B1B2_MANIFEST = "data/experiments/cry1_cry2_apo_holo_100cyc_44win_b1_b2/data/staged_b1b2_72_manifest.csv"
FAD_MANIFEST = "data/experiments/cry1_cry2_fad_gci_titrations/data/staged_fad_gci_48_manifest.csv"
WIN44_LONG = "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_b1b2_44win_windows_long.csv"

SITE_ORDER = ("CRY1_W01", "CRY1_W02", "CRY1_W04", "CRY1_W18")
HOMOLOG_MAP = {
    "CRY1_W01": "WA1",
    "CRY1_W02": "WA2",
    "CRY1_W04": "WC",
    "CRY1_W18": "WE",
}
STRUCTURES = (
    ("cry1_6kx4", "6KX4", "apo", "none", "Trp399-mid", B1B2_MANIFEST),
    ("cry1_7dli", "7DLI", "holo", "KL001", "Trp399-out", FAD_MANIFEST),
)

# Empirical RTX 4090 packed k=6 benchmark rate: 2.15 GPU-h/task (16 tasks = 34.40 GPU-h).
GRES_GPU = 1
K_PACKED = 6
WALL_SECONDS = 46440.0
GPU_HOURS = 2.15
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


def stage_cry1_flex(zip_path: Path, out_path: Path) -> list[dict[str, object]]:
    with zipfile.ZipFile(zip_path) as zf:
        n_win, b_min, b_max, max_db = _verify_44win_schedule(zf)
        b1b2_rows = _load_csv_from_zip(zf, B1B2_MANIFEST)
        fad_rows = _load_csv_from_zip(zf, FAD_MANIFEST)

    index: dict[tuple[str, str], dict[str, str]] = {}
    for src_rows in (b1b2_rows, fad_rows):
        for r in src_rows:
            key = (r["structure_id"], r["site_id"])
            if key not in index:
                index[key] = r

    out_rows: list[dict[str, object]] = []
    seen_seeds: set[int] = set()
    task_idx = 0
    pair_idx = 0
    for struct_id, pdb_id, state, ligand, trp_rotamer, source_member in STRUCTURES:
        for site_id in SITE_ORDER:
            src = index[(struct_id, site_id)]
            pair_id = f"cry1_pair_{pair_idx:02d}_{pdb_id.lower()}_{HOMOLOG_MAP[site_id].lower()}"
            pair_idx += 1
            for sidechain_mode, trp_k, trp_free in (
                ("rigid_pocket", 100.0, 0),
                ("trp399_free", 0.0, 1),
            ):
                seed = 20264800 + task_idx
                unique_seed_ok = int(seed not in seen_seeds)
                seen_seeds.add(seed)

                # Pack index across unified Arm 4B (32 tasks = 5x6 + 1x2; CRY1 fills p0, p1, and p2[0..3]).
                pack_id = f"arm4b_p{task_idx // K_PACKED}"
                meas_cl = float(src["measured_solute_clearance_A"])
                guard8_calc = WALL_SECONDS * GRES_GPU / (3600.0 * K_PACKED)
                guard8_ok = int(abs(GPU_HOURS - guard8_calc) < GUARD8_TOL)
                pdb_ok = int(pdb_id in APPROVED_PDBS)
                sched_ok = int(n_win == 44 and max_db <= 0.875 + 1e-9)
                clr_ok = int(meas_cl >= 2.0)
                sha_ok = int(_is_sha256(src["prmtop_sha256"]) and _is_sha256(src["rst7_sha256"]))
                verified_ok = int(pdb_ok and sched_ok and unique_seed_ok and clr_ok and guard8_ok and sha_ok)

                out_rows.append({
                    "task_uid": f"f4_4b_cry1_{task_idx:02d}_{pdb_id.lower()}_{HOMOLOG_MAP[site_id].lower()}_{sidechain_mode}",
                    "task_id": task_idx,
                    "arm": "4B",
                    "pair_id": pair_id,
                    "pack_id": pack_id,
                    "isoform": "CRY1",
                    "structure_id": struct_id,
                    "pdb_id": pdb_id,
                    "state": state,
                    "ligand": ligand,
                    "trp_residue": "TRP399",
                    "trp_rotamer": trp_rotamer,
                    "sidechain_mode": sidechain_mode,
                    "trp_sidechain_free": trp_free,
                    "backbone_k_kj_mol_nm2": 100.0,
                    "trp_restraint_k_kj_mol_nm2": trp_k,
                    "site_id": site_id,
                    "homologous_site": HOMOLOG_MAP[site_id],
                    "non_labile": int(src["non_labile"]),
                    "p_cryst": float(src["p_cryst"]),
                    "mean_b_norm": float(src["mean_b_norm"]),
                    "solute_heavy_atoms_4a": int(src["solute_heavy_atoms_4a"]),
                    "min_any_holo_lig_dist_A": float(src["min_any_holo_lig_dist_A"]),
                    "boundary_mode": "restrained",
                    "protocol": "active_wall_GCI_REX",
                    "free_pocket_radius_A": 15.0,
                    "sphere_radius_A": float(src["sphere_radius_A"]),
                    "sphere_x_A": float(src["sphere_x_A"]),
                    "sphere_y_A": float(src["sphere_y_A"]),
                    "sphere_z_A": float(src["sphere_z_A"]),
                    "raw_solute_clearance_A": float(src["raw_solute_clearance_A"]),
                    "measured_solute_clearance_A": meas_cl,
                    "local_nudge_A": float(src["local_nudge_A"]),
                    "kabsch_pocket_ca_rmsd_A": float(src["kabsch_pocket_ca_rmsd_A"]),
                    "num_windows": n_win,
                    "b_min": b_min,
                    "b_max": b_max,
                    "max_db_dense": max_db,
                    "cycles": 100,
                    "attempts": 400,
                    "md_steps": 2500,
                    "window_ns": 0.5,
                    "aggregate_ns": 22.0,
                    "num_ghosts": 100,
                    "swap_interval": 1,
                    "swaps_per_cycle": 88,
                    "seed": seed,
                    "gres_gpu": GRES_GPU,
                    "k_packed": K_PACKED,
                    "wall_seconds": WALL_SECONDS,
                    "gpu_hours": GPU_HOURS,
                    "remote_prmtop": src["remote_prmtop"],
                    "remote_rst7": src["remote_rst7"],
                    "prmtop_sha256": src["prmtop_sha256"],
                    "rst7_sha256": src["rst7_sha256"],
                    "source_manifest": source_member,
                    "pdb_only_ok": pdb_ok,
                    "schedule_44win_ok": sched_ok,
                    "unique_seed_ok": unique_seed_ok,
                    "clearance_ge_2a_ok": clr_ok,
                    "guard8_budget_ok": guard8_ok,
                    "staging_verified_ok": verified_ok,
                })
                task_idx += 1

    if len(out_rows) != 16:
        raise ValueError(f"Expected 16 CRY1 Arm 4B tasks, got {len(out_rows)}")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        writer.writeheader()
        writer.writerows(out_rows)
    return out_rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--zip", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    rows = stage_cry1_flex(args.zip, args.out)
    n_ok = sum(int(r["staging_verified_ok"]) for r in rows)
    total_gpuh = sum(float(r["gpu_hours"]) for r in rows)
    print(f"staged {len(rows)} CRY1 Arm 4B tasks ({n_ok}/{len(rows)} verified, {total_gpuh:.2f} GPU-h) -> {args.out}")


if __name__ == "__main__":
    main()
