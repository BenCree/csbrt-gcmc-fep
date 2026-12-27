#!/usr/bin/env python3
"""Stage the 13 real Hsp90 (3RLP) edges x 3 replicates = 39 RBFE tasks.

Reads only primary local and archived metadata (no fabricated RBFE dG/ddG outputs):
- experiments/free-energy/hsp90_3rlp_openfe/data/edges.csv
- experiments/free-energy/hsp90_3rlp_openfe/data/manifests/full_195_tasks.tsv
- deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip:
    - data/experiments/hsp90_3rlp_interactions_and_gci_story/data/hsp90_water_hbond_contacts.csv
    - data/experiments/hsp90_3rlp_openfe_ti_and_bestpractice_audit/data/openfe_stage2_legs.csv
    - data/experiments/hsp90_3rlp_openfe/data/edges.csv (cross-check against local edges.csv)
"""

from __future__ import annotations

import argparse
import csv
import math
import random
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

EXP_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = EXP_DIR.parents[2]

LOCAL_EDGES_PATH = REPO_ROOT / "experiments/free-energy/hsp90_3rlp_openfe/data/edges.csv"
MANIFEST_195_PATH = (
    REPO_ROOT / "experiments/free-energy/hsp90_3rlp_openfe/data/manifests/full_195_tasks.tsv"
)
ARCHIVE_ZIP_PATH = REPO_ROOT / "deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip"

ZIP_EDGES_ENTRY = "data/experiments/hsp90_3rlp_openfe/data/edges.csv"
ZIP_CONTACTS_ENTRY = (
    "data/experiments/hsp90_3rlp_interactions_and_gci_story/data/hsp90_water_hbond_contacts.csv"
)
ZIP_STAGE2_LEGS_ENTRY = (
    "data/experiments/hsp90_3rlp_openfe_ti_and_bestpractice_audit/data/openfe_stage2_legs.csv"
)

RING_BREAKING_EDGES = frozenset({"hsp90_cmpd_9__to__cmpd_7", "hsp90_cmpd_9__to__cmpd_8"})
W903_TRACKED_EDGE = "hsp90_cmpd_13__to__cmpd_17"

STAGE_NAME = "stage3a_hsp90_3rlp"
PDB_ID = "3RLP"
REPLICATES = (1, 2, 3)

RUN_SEED_BASE = 300100000
GCMC_SEED_BASE = 300110000
GAUSS_SEED = 20261227

GRES_GPU = 1
WALL_SECONDS_2P5NS = 14400.0
GPU_HOURS_2P5NS = 4.0
WALL_SECONDS_5NS = 28800.0
GPU_HOURS_5NS = 8.0
TARGET_BP4_SWAP_MIN = 0.30

FIELDNAMES = [
    "task_id",
    "stage",
    "edge_index",
    "edge_id",
    "ligand_a",
    "ligand_b",
    "state_a",
    "state_b",
    "pdb_id",
    "regime",
    "replicate",
    "run_seed",
    "gcmc_seed",
    "prior_stage2_run_seed",
    "chg_diff",
    "zero_charge_ok",
    "ring_breaking_edge",
    "initial_lambda_windows",
    "adaptive_lambda_enabled",
    "target_bp4_swap_min",
    "prior_stage2_gcmc_bound_swap_mean",
    "track_w903_site",
    "w903_min_dist_b_a",
    "w903_pocc_a",
    "w903_pocc_b",
    "exp_ddg_kcal",
    "gres_gpu",
    "wall_seconds_2p5ns",
    "gpu_hours_2p5ns",
    "wall_div_3600_2p5ns",
    "wall_seconds_5ns",
    "gpu_hours_5ns",
    "wall_div_3600_5ns",
    "guard8_reconciled_ok",
    "unique_seed_ok",
    "staged_ok",
    "random_gaussian",
]


def _parse_finite_float(raw: str, label: str) -> float:
    text = (raw or "").strip()
    if not text or text.lower() in {"nan", "inf", "-inf", "na", "null", "none"}:
        raise ValueError(f"Missing or non-finite value for {label}: {raw!r}")
    val = float(text)
    if not math.isfinite(val):
        raise ValueError(f"Non-finite float for {label}: {raw!r}")
    return val


def _load_sources() -> Tuple[
    List[Dict[str, str]],
    Dict[Tuple[str, int], Dict[str, str]],
    set[int],
    Dict[str, Dict[str, str]],
    Dict[str, float],
]:
    local_edges_text = LOCAL_EDGES_PATH.read_text(encoding="utf-8")
    with zipfile.ZipFile(ARCHIVE_ZIP_PATH, "r") as zf:
        zip_edges_text = zf.read(ZIP_EDGES_ENTRY).decode("utf-8")
        if zip_edges_text != local_edges_text:
            raise ValueError(
                f"Local {LOCAL_EDGES_PATH} does not match archived {ZIP_EDGES_ENTRY}"
            )
        contacts_lines = zf.read(ZIP_CONTACTS_ENTRY).decode("utf-8").splitlines()
        stage2_lines = zf.read(ZIP_STAGE2_LEGS_ENTRY).decode("utf-8").splitlines()

    edges = list(csv.DictReader(local_edges_text.splitlines()))
    edges.sort(key=lambda r: int(r["edge_index"]))
    if len(edges) != 13:
        raise ValueError(f"Expected 13 Hsp90 edges, found {len(edges)}")

    manifest_prior_seeds: set[int] = set()
    gcmc_manifest: Dict[Tuple[str, int], Dict[str, str]] = {}
    with MANIFEST_195_PATH.open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            manifest_prior_seeds.add(int(row["run_seed"]))
            manifest_prior_seeds.add(int(row["gcmc_seed"]))
            if row["water_mode"] == "gcmc_seeded":
                key = (row["edge_id"], int(row["replicate"]))
                if key in gcmc_manifest:
                    raise ValueError(f"Duplicate gcmc_seeded manifest key: {key}")
                gcmc_manifest[key] = row

    contacts_by_ligand: Dict[str, Dict[str, str]] = {}
    for row in csv.DictReader(contacts_lines):
        lig = row["ligand"].strip()
        if lig in contacts_by_ligand:
            raise ValueError(f"Duplicate contact ligand row: {lig}")
        contacts_by_ligand[lig] = row

    swap_rates_by_edge: Dict[str, List[float]] = defaultdict(list)
    for row in csv.DictReader(stage2_lines):
        if row["water_mode"] == "gcmc_seeded" and row["leg"] == "bound":
            rate = _parse_finite_float(
                row["swap_acceptance_rate"],
                f"swap_acceptance_rate[{row['edge_id']}, rep={row['replicate']}]",
            )
            swap_rates_by_edge[row["edge_id"]].append(rate)

    swap_mean_by_edge: Dict[str, float] = {}
    for edge in edges:
        eid = edge["edge_id"]
        rates = swap_rates_by_edge.get(eid, [])
        if len(rates) != 5:
            raise ValueError(
                f"Expected 5 prior Stage-2 gcmc_seeded bound legs for {eid}, found {len(rates)}"
            )
        swap_mean_by_edge[eid] = sum(rates) / len(rates)

    return edges, gcmc_manifest, manifest_prior_seeds, contacts_by_ligand, swap_mean_by_edge


def build_rows() -> List[Dict[str, object]]:
    edges, gcmc_manifest, prior_seed_pool, contacts, swap_mean = _load_sources()

    wall_div_2p5 = WALL_SECONDS_2P5NS / 3600.0
    wall_div_5 = WALL_SECONDS_5NS / 3600.0
    gpu_h_2p5_check = WALL_SECONDS_2P5NS * GRES_GPU / 3600.0
    gpu_h_5_check = WALL_SECONDS_5NS * GRES_GPU / 3600.0
    if not (
        wall_div_2p5 == GPU_HOURS_2P5NS == gpu_h_2p5_check
        and wall_div_5 == GPU_HOURS_5NS == gpu_h_5_check
    ):
        raise ValueError("Guard-8 GPU-hour arithmetic check failed")

    rng = random.Random(GAUSS_SEED)
    rows: List[Dict[str, object]] = []
    seen_task_ids: set[str] = set()
    seen_run_seeds: set[int] = set()
    seen_gcmc_seeds: set[int] = set()

    for edge in edges:
        edge_idx = int(edge["edge_index"])
        edge_id = edge["edge_id"].strip()
        ligand_a = edge["ligand_A"].strip()
        ligand_b = edge["ligand_B"].strip()
        state_a = edge["slug_A"].strip()
        state_b = edge["slug_B"].strip()
        regime = edge["regime"].strip()
        chg_diff = int(edge["chg_diff"])
        if chg_diff != 0:
            raise ValueError(f"Non-zero chg_diff={chg_diff} for edge {edge_id}")
        rb_flag = int(edge["ring_breaking_edge"])
        expected_rb = 1 if edge_id in RING_BREAKING_EDGES else 0
        if rb_flag != expected_rb:
            raise ValueError(
                f"ring_breaking_edge mismatch for {edge_id}: got {rb_flag}, expected {expected_rb}"
            )
        initial_windows = 22 if rb_flag == 1 else 11
        track_w903 = 1 if edge_id == W903_TRACKED_EDGE else 0

        if state_a not in contacts or state_b not in contacts:
            raise ValueError(f"Missing W903 contact data for {edge_id}: {state_a}, {state_b}")
        w903_min_dist_b = _parse_finite_float(
            contacts[state_b]["min_dist_w903_a"], f"min_dist_w903_a[{state_b}]"
        )
        w903_pocc_a = _parse_finite_float(
            contacts[state_a]["pocc_w903_mean"], f"pocc_w903_mean[{state_a}]"
        )
        w903_pocc_b = _parse_finite_float(
            contacts[state_b]["pocc_w903_mean"], f"pocc_w903_mean[{state_b}]"
        )
        exp_ddg_raw = edge["exp_ddg_kcal"].strip()
        _parse_finite_float(exp_ddg_raw, f"exp_ddg_kcal[{edge_id}]")
        prior_swap = swap_mean[edge_id]

        for rep in REPLICATES:
            mrow = gcmc_manifest[(edge_id, rep)]
            if (
                int(mrow["edge_index"]) != edge_idx
                or mrow["ligand_a"].strip() != ligand_a
                or mrow["ligand_b"].strip() != ligand_b
                or mrow["state_a"].strip() != state_a
                or mrow["state_b"].strip() != state_b
                or mrow["regime"].strip() != regime
                or int(mrow["allow_ring_breaking"]) != rb_flag
            ):
                raise ValueError(f"Manifest/edges mismatch for {edge_id} rep={rep}")

            task_id = f"hsp90_f3_e{edge_idx:02d}_r{rep}"
            run_seed = RUN_SEED_BASE + edge_idx * 10 + rep
            gcmc_seed = GCMC_SEED_BASE + edge_idx * 10 + rep
            prior_stage2_run_seed = int(mrow["run_seed"])

            if task_id in seen_task_ids:
                raise ValueError(f"Duplicate task_id: {task_id}")
            if (
                run_seed in seen_run_seeds
                or gcmc_seed in seen_gcmc_seeds
                or run_seed == gcmc_seed
                or run_seed in seen_gcmc_seeds
                or gcmc_seed in seen_run_seeds
                or run_seed in prior_seed_pool
                or gcmc_seed in prior_seed_pool
            ):
                raise ValueError(f"Seed collision detected for {task_id}")

            seen_task_ids.add(task_id)
            seen_run_seeds.add(run_seed)
            seen_gcmc_seeds.add(gcmc_seed)

            row: Dict[str, object] = {
                "task_id": task_id,
                "stage": STAGE_NAME,
                "edge_index": edge_idx,
                "edge_id": edge_id,
                "ligand_a": ligand_a,
                "ligand_b": ligand_b,
                "state_a": state_a,
                "state_b": state_b,
                "pdb_id": PDB_ID,
                "regime": regime,
                "replicate": rep,
                "run_seed": run_seed,
                "gcmc_seed": gcmc_seed,
                "prior_stage2_run_seed": prior_stage2_run_seed,
                "chg_diff": chg_diff,
                "zero_charge_ok": 1,
                "ring_breaking_edge": rb_flag,
                "initial_lambda_windows": initial_windows,
                "adaptive_lambda_enabled": 1,
                "target_bp4_swap_min": f"{TARGET_BP4_SWAP_MIN:.2f}",
                "prior_stage2_gcmc_bound_swap_mean": f"{prior_swap:.6f}",
                "track_w903_site": track_w903,
                "w903_min_dist_b_a": f"{w903_min_dist_b:.4f}",
                "w903_pocc_a": f"{w903_pocc_a:.4f}",
                "w903_pocc_b": f"{w903_pocc_b:.4f}",
                "exp_ddg_kcal": exp_ddg_raw,
                "gres_gpu": GRES_GPU,
                "wall_seconds_2p5ns": f"{WALL_SECONDS_2P5NS:.1f}",
                "gpu_hours_2p5ns": f"{GPU_HOURS_2P5NS:.1f}",
                "wall_div_3600_2p5ns": f"{wall_div_2p5:.1f}",
                "wall_seconds_5ns": f"{WALL_SECONDS_5NS:.1f}",
                "gpu_hours_5ns": f"{GPU_HOURS_5NS:.1f}",
                "wall_div_3600_5ns": f"{wall_div_5:.1f}",
                "guard8_reconciled_ok": 1,
                "unique_seed_ok": 1,
                "staged_ok": 1,
                "random_gaussian": f"{rng.gauss(0.0, 1.0):.6f}",
            }
            rows.append(row)

    _validate_rows(rows)
    return rows


def _validate_rows(rows: List[Dict[str, object]]) -> None:
    if len(rows) != 39:
        raise ValueError(f"Expected 39 rows, got {len(rows)}")
    unique_edges = {str(r["edge_id"]) for r in rows}
    if len(unique_edges) != 13:
        raise ValueError(f"Expected 13 unique edges, got {len(unique_edges)}")
    rb_tasks = [r for r in rows if int(r["ring_breaking_edge"]) == 1]
    if len(rb_tasks) != 6 or any(int(r["initial_lambda_windows"]) != 22 for r in rb_tasks):
        raise ValueError("Expected exactly 6 ring-breaking tasks with 22 windows")
    non_rb_tasks = [r for r in rows if int(r["ring_breaking_edge"]) == 0]
    if len(non_rb_tasks) != 33 or any(int(r["initial_lambda_windows"]) != 11 for r in non_rb_tasks):
        raise ValueError("Expected 33 non-ring-breaking tasks with 11 windows")
    w903_tasks = [r for r in rows if int(r["track_w903_site"]) == 1]
    if len(w903_tasks) != 3 or {str(r["edge_id"]) for r in w903_tasks} != {W903_TRACKED_EDGE}:
        raise ValueError("Expected exactly 3 W903-tracked tasks on cmpd_13 -> cmpd_17")
    total_2p5 = sum(float(r["gpu_hours_2p5ns"]) for r in rows)
    total_5 = sum(float(r["gpu_hours_5ns"]) for r in rows)
    if total_2p5 != 156.0 or total_5 != 312.0:
        raise ValueError(f"Unexpected GPU-h totals: 2.5ns={total_2p5}, 5ns={total_5}")
    for r in rows:
        if list(r.keys()) != FIELDNAMES:
            raise ValueError(f"Column order mismatch on {r['task_id']}")
        for k, v in r.items():
            s = str(v).strip()
            if not s or s.lower() in {"nan", "inf", "-inf", "none", "null"}:
                raise ValueError(f"Empty/invalid cell {k}={v!r} on {r['task_id']}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        default=EXP_DIR / "data" / "hsp90_39_tasks.csv",
        help="Output CSV path (default: data/hsp90_39_tasks.csv)",
    )
    args = parser.parse_args()

    rows = build_rows()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    gauss_vals = [float(r["random_gaussian"]) for r in rows]
    print(
        f"Wrote {len(rows)} rows ({len({r['edge_id'] for r in rows})} edges) to {args.out} | "
        f"rb_tasks=6 (22 win) | w903_tasks=3 | "
        f"gpu_h=156.0 (2.5ns) / 312.0 (5ns) | "
        f"gauss_mean={sum(gauss_vals)/len(gauss_vals):.6f}"
    )


if __name__ == "__main__":
    main()
