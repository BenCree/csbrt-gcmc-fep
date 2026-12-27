#!/usr/bin/env python3
"""Stage the 76 water_set complex manifests for F5 (20-frame SPO-GCMC explicit 6.0 A shells).

Reads strictly read-only from:
  experiments/free-energy/water_regime_atlas/data/waterset_targets.csv
  experiments/free-energy/water_regime_atlas/data/waterset_edges.csv

Never fabricates MD/QM energies or binding affinity predictions. Stages only:
  - primary-source complex identity and pocket-water counts
  - explicit 6.0 A hydration-shell and 20-frame SPO-GCMC protocol metadata (OBC2 disabled)
  - deterministic collision-free 31-bit RNG seeds
  - Guard-8 planned RTX 4090 GPU-hour budgets (wall_seconds * gres_gpu / (3600 * k_packed))
  - seeded N(0, 1) Gaussian null column for RANDOM_GAUSSIAN_NULL_CONTROL
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import math
import random
import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
DEFAULT_TARGETS = REPO_ROOT / "experiments/free-energy/water_regime_atlas/data/waterset_targets.csv"
DEFAULT_EDGES = REPO_ROOT / "experiments/free-energy/water_regime_atlas/data/waterset_edges.csv"
DEFAULT_OUT = Path(__file__).resolve().parents[1] / "data/waterset_76_shells.csv"

EXPECTED_TARGET_COUNTS = {
    "brd4": 8,
    "chk1": 13,
    "hsp90_kung": 11,
    "hsp90_woodhead": 4,
    "scyt_dehyd": 7,
    "taf12": 8,
    "thrombin": 21,
    "urokinase": 4,
}
EXPECTED_TOTAL = 76
SHELL_RADIUS_A = 6.0
N_SPO_GCMC_FRAMES = 20
WALL_SECONDS_GCMC = 540.0       # 0.15 GPU-h per complex on RTX 4090
WALL_SECONDS_MLIP = 8280.0 / 94 # 2.30 GPU-h / 94 complexes total (MACE-POLAR-1M + UMA)
GRES_GPU = 1
K_PACKED = 1
GUARD8_TOL = 1e-6
NULL_RNG_SEED = 20261227


def _slug(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_")


def _deterministic_seed(key: str) -> int:
    digest = hashlib.sha256(key.encode("utf-8")).hexdigest()
    seed = int(digest[:8], 16) % (2**31 - 1)
    return seed if seed > 0 else 1


def _guard8_gpu_hours(wall_seconds: float, gres_gpu: int, k_packed: int) -> float:
    if wall_seconds < 0 or gres_gpu <= 0 or k_packed <= 0:
        raise ValueError("invalid Guard-8 budget inputs")
    return wall_seconds * gres_gpu / (3600.0 * k_packed)


def stage_waterset_shells(
    targets_csv: Path = DEFAULT_TARGETS,
    edges_csv: Path = DEFAULT_EDGES,
    out_csv: Path = DEFAULT_OUT,
) -> list[dict[str, object]]:
    with targets_csv.open(newline="", encoding="utf-8") as fh:
        targets_rows = list(csv.DictReader(fh))
    with edges_csv.open(newline="", encoding="utf-8") as fh:
        edge_rows = list(csv.DictReader(fh))

    target_meta: dict[str, dict[str, str]] = {}
    for row in targets_rows:
        t = row["target"].strip()
        target_meta[t] = row
        exp_n = EXPECTED_TARGET_COUNTS.get(t)
        got_n = int(row["n_ligands"])
        if exp_n is None or got_n != exp_n:
            raise ValueError(f"target {t!r}: expected n_ligands={exp_n}, got {got_n}")

    if set(target_meta) != set(EXPECTED_TARGET_COUNTS):
        raise ValueError(f"target set mismatch: {sorted(target_meta)}")

    ligands_by_target: dict[str, set[str]] = collections.defaultdict(set)
    for row in edge_rows:
        t = row["target"].strip()
        if t not in target_meta:
            raise ValueError(f"unexpected target in edges CSV: {t!r}")
        for col in ("ligand_A", "ligand_B"):
            val = row[col].strip()
            if val:
                ligands_by_target[t].add(val)

    total_ligs = sum(len(v) for v in ligands_by_target.values())
    if total_ligs != EXPECTED_TOTAL:
        raise ValueError(f"expected {EXPECTED_TOTAL} ligands across 8 targets, got {total_ligs}")

    for t, exp_n in EXPECTED_TARGET_COUNTS.items():
        if len(ligands_by_target[t]) != exp_n:
            raise ValueError(f"target {t!r}: edges contain {len(ligands_by_target[t])} ligands, expected {exp_n}")

    null_rng = random.Random(NULL_RNG_SEED)
    used_seeds: set[int] = set()
    used_ids: set[str] = set()
    staged: list[dict[str, object]] = []

    wall_gcmc = round(WALL_SECONDS_GCMC, 6)
    wall_mlip = round(WALL_SECONDS_MLIP, 6)
    wall_total = round(wall_gcmc + wall_mlip, 6)
    gpu_hours = round(_guard8_gpu_hours(wall_total, GRES_GPU, K_PACKED), 8)
    guard8_err = abs(gpu_hours - _guard8_gpu_hours(wall_total, GRES_GPU, K_PACKED))

    for target in sorted(EXPECTED_TARGET_COUNTS):
        meta = target_meta[target]
        pdb_id = meta["pdb_id"].strip().upper()
        for ligand in sorted(ligands_by_target[target]):
            complex_id = f"{target}__{_slug(ligand)}"
            if complex_id in used_ids:
                raise ValueError(f"duplicate complex_id: {complex_id}")
            used_ids.add(complex_id)

            seed = _deterministic_seed(f"F5:waterset:{complex_id}")
            while seed in used_seeds:
                seed = (seed + 1) % (2**31 - 1) or 1
            used_seeds.add(seed)

            pbc_enabled = 1
            obc2_enabled = 0
            guard8_ok = int(math.isfinite(guard8_err) and guard8_err < GUARD8_TOL)
            staged_ok = int(
                SHELL_RADIUS_A == 6.0
                and N_SPO_GCMC_FRAMES == 20
                and pbc_enabled == 1
                and obc2_enabled == 0
                and seed > 0
                and guard8_ok == 1
            )

            staged.append({
                "complex_id": complex_id,
                "target": target,
                "pdb_id": pdb_id,
                "ligand_id": ligand,
                "n_rcsb_waters": int(meta["n_rcsb_waters"]),
                "n_rcsb_buried_waters": int(meta["n_rcsb_buried_waters"]),
                "n_input_waters": int(meta["n_input_waters"]),
                "n_pocket_waters_stripped_in_input": int(meta["n_pocket_waters_stripped_in_input"]),
                "n_target_labile": int(meta["n_labile"]),
                "n_target_dewet_structural": int(meta["n_dewet_structural"]),
                "n_target_intact_structural": int(meta["n_intact_structural"]),
                "shell_radius_A": SHELL_RADIUS_A,
                "n_spo_gcmc_frames": N_SPO_GCMC_FRAMES,
                "pbc_enabled": pbc_enabled,
                "obc2_enabled": obc2_enabled,
                "mlip_models": "MACE-POLAR-1M;UMA",
                "rng_seed": seed,
                "wall_seconds_gcmc": wall_gcmc,
                "wall_seconds_mlip": wall_mlip,
                "wall_seconds": wall_total,
                "gres_gpu": GRES_GPU,
                "k_packed": K_PACKED,
                "gpu_hours": gpu_hours,
                "guard8_abs_err_gpu_h": round(guard8_err, 12),
                "guard8_reconciled_ok": guard8_ok,
                "staged_ok": staged_ok,
                "gaussian_null": round(null_rng.gauss(0.0, 1.0), 6),
            })

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(staged[0].keys())
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(staged)

    return staged


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--targets", type=Path, default=DEFAULT_TARGETS)
    ap.add_argument("--edges", type=Path, default=DEFAULT_EDGES)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()
    rows = stage_waterset_shells(args.targets, args.edges, args.out)
    total_gpu_h = sum(float(r["gpu_hours"]) for r in rows)
    print(f"staged {len(rows)} water_set complexes -> {args.out} ({total_gpu_h:.6f} GPU-h planned)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
