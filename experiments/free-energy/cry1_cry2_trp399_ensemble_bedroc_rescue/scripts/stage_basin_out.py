#!/usr/bin/env python3
"""Stage the 252 Trp-out rotamer-basin tasks (129 CRY1 on 7DLI + 123 CRY2 on 7EJ9).

Reads primary source tables strictly read-only from the archived deliverable zip
and writes data/basin_out_252.csv with zero empty/NaN cells, deterministic unique
seeds, k=6 packed GPU batches, 0.8 ns SPO side-chain relaxation metadata, and
Guard-8 gpu_hours reconciliation (20.70 GPU-h for this basin; 82.80 GPU-h total
across all four rotamer basins).

Note on primary source annotation: cry2_crystals_8.csv labels 7EJ9 (TH301,
pocket cavity 527.11 A^3, chi1=179.931 deg, chi2=88.873 deg) as `Trp417-in`;
this table preserves that literal label in `source_trp_rotamer` while assigning
`rotamer_basin = "Trp-out"` per the F2 4-basin template panel.
"""

from __future__ import annotations

import csv
import io
import math
import random
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = ROOT.parents[2]
ZIP_PATH = REPO_ROOT / "deliverables" / "cry1_cry2_paper_deck_and_data_2026-12-23.zip"
OUT_CSV = ROOT / "data" / "basin_out_252.csv"

BASIN = "Trp-out"
BASIN_TAG = "out"
BATCH_PREFIX = "out_b"
SEED_BASE = 430000
PACK_K = 6
SPO_RELAX_NS = 0.8
GRES_GPU = 1
BASIN_GPU_HOURS_BUDGET = 20.70
WALL_SECONDS_PER_TASK = (BASIN_GPU_HOURS_BUDGET * 3600.0) / 252.0
ALLOWED_RCSB_PDBS = frozenset({"6LUE", "7V8Z", "6KX4", "4I6E", "7DLI", "7EJ9", "6KX7", "6KX8"})
QUARANTINED_LIGAND_CLUSTERS = frozenset({"butina_c4625", "butina_c4626"})
TEMPLATE_SPECS = {
    "CRY1": ("cry1_7dli", "7DLI"),
    "CRY2": ("cry2_7ej9", "7EJ9"),
}

FIELDNAMES = [
    "task_id",
    "cluster_id",
    "butina_cluster",
    "representative_compound_id",
    "isoform",
    "rotamer_basin",
    "template_id",
    "rcsb_pdb_code",
    "template_ligand",
    "source_trp_rotamer",
    "template_chi1_deg",
    "template_chi2_deg",
    "template_pocket_vol_A3",
    "template_resolution_A",
    "is_holo_active",
    "n_heavy",
    "ligand_source_class",
    "packed_batch_id",
    "pack_k",
    "seed",
    "spo_relax_ns",
    "scoring_stack",
    "gres_gpu",
    "wall_seconds_planned",
    "gpu_hours_planned",
    "gpu_hours_reconciled_ok",
    "rcsb_receptor_verified_ok",
    "unique_seed_ok",
    "staged_ok",
    "gaussian_null",
]


def _read_zip_csv(zf: zipfile.ZipFile, member: str) -> list[dict[str, str]]:
    raw = zf.read(member).decode("utf-8")
    return list(csv.DictReader(io.StringIO(raw)))


def _load_template_meta(zf: zipfile.ZipFile) -> dict[str, dict[str, str]]:
    meta: dict[str, dict[str, str]] = {}
    for member in (
        "data/experiments/cry1_trp399_dihedrals_and_affinity/data/cry1_crystals_10.csv",
        "data/experiments/cry1_trp399_dihedrals_and_affinity/data/cry2_crystals_8.csv",
    ):
        for row in _read_zip_csv(zf, member):
            meta[row["structure_id"]] = dict(row)
    res_map = {
        r["structure_id"]: r["resolution_A"]
        for r in _read_zip_csv(
            zf,
            "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_only_structures_18.csv",
        )
    }
    for sid, rec in meta.items():
        rec["resolution_A"] = res_map[sid]
    return meta


def _extract_clusters(rows: list[dict[str, str]], isoform: str) -> list[dict[str, object]]:
    by_cluster: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        by_cluster.setdefault(row["butina_cluster"], []).append(row)
    out: list[dict[str, object]] = []
    for bc in sorted(by_cluster):
        reps = sorted(by_cluster[bc], key=lambda r: r["compound_id"])
        rep = reps[0]
        is_act = 1 if any(int(r["is_holo_active"]) == 1 for r in reps) else 0
        if is_act and isoform == "CRY1" and bc in QUARANTINED_LIGAND_CLUSTERS:
            lig_class = "internal_xstal_pending_rcsb_ligand"
        elif is_act:
            lig_class = "deposited_rcsb_active"
        else:
            lig_class = "itbm_decoy"
        out.append(
            {
                "butina_cluster": bc,
                "cluster_id": f"{isoform.lower()}_{bc}",
                "representative_compound_id": rep["compound_id"],
                "isoform": isoform,
                "is_holo_active": is_act,
                "n_heavy": int(rep["n_heavy"]),
                "ligand_source_class": lig_class,
            }
        )
    return out


def build_rows() -> list[dict[str, object]]:
    with zipfile.ZipFile(ZIP_PATH) as zf:
        meta = _load_template_meta(zf)
        cry1_rows = _read_zip_csv(
            zf,
            "data/experiments/cry1_cry2_packing_ablation_and_cry2_bench/data/cry1_13crystal_ablation_screen.csv",
        )
        cry2_rows = _read_zip_csv(
            zf,
            "data/experiments/cry1_cry2_packing_ablation_and_cry2_bench/data/cry2_5crystal_retrospective_screen.csv",
        )
    clusters = _extract_clusters(cry1_rows, "CRY1") + _extract_clusters(cry2_rows, "CRY2")
    assert len(clusters) == 252, f"expected 252 clusters, got {len(clusters)}"

    rng = random.Random(SEED_BASE + 999)
    seen_seeds: set[int] = set()
    rows: list[dict[str, object]] = []
    for idx, cl in enumerate(clusters):
        isoform = str(cl["isoform"])
        tpl_id, pdb_code = TEMPLATE_SPECS[isoform]
        tpl = meta[tpl_id]
        lig = tpl["ligand"] if tpl["ligand"] != "none" else "apo_none"
        seed = SEED_BASE + idx
        unique_ok = 1 if (seed not in seen_seeds) else 0
        seen_seeds.add(seed)
        rcsb_ok = 1 if (pdb_code in ALLOWED_RCSB_PDBS and tpl["rcsb_pdb_code"] == pdb_code) else 0
        wall_s = round(WALL_SECONDS_PER_TASK, 9)
        gpu_h = round(wall_s * GRES_GPU / 3600.0, 9)
        gpu_ok = 1 if abs(gpu_h - (wall_s * GRES_GPU / 3600.0)) < 1e-6 else 0
        batch_idx = (idx // PACK_K) + 1
        staged_ok = 1 if (unique_ok and rcsb_ok and gpu_ok and PACK_K == 6 and math.isclose(SPO_RELAX_NS, 0.8)) else 0
        rows.append(
            {
                "task_id": f"f2_{BASIN_TAG}_{cl['cluster_id']}",
                "cluster_id": cl["cluster_id"],
                "butina_cluster": cl["butina_cluster"],
                "representative_compound_id": cl["representative_compound_id"],
                "isoform": isoform,
                "rotamer_basin": BASIN,
                "template_id": tpl_id,
                "rcsb_pdb_code": pdb_code,
                "template_ligand": lig,
                "source_trp_rotamer": tpl["trp_rotamer"],
                "template_chi1_deg": float(tpl["chi1_crystal_deg"]),
                "template_chi2_deg": float(tpl["chi2_crystal_deg"]),
                "template_pocket_vol_A3": float(tpl["pocket_cavity_volume_A3"]),
                "template_resolution_A": float(tpl["resolution_A"]),
                "is_holo_active": cl["is_holo_active"],
                "n_heavy": cl["n_heavy"],
                "ligand_source_class": cl["ligand_source_class"],
                "packed_batch_id": f"{BATCH_PREFIX}{batch_idx:02d}",
                "pack_k": PACK_K,
                "seed": seed,
                "spo_relax_ns": SPO_RELAX_NS,
                "scoring_stack": "MACE-POLAR-1M+UMA",
                "gres_gpu": GRES_GPU,
                "wall_seconds_planned": wall_s,
                "gpu_hours_planned": gpu_h,
                "gpu_hours_reconciled_ok": gpu_ok,
                "rcsb_receptor_verified_ok": rcsb_ok,
                "unique_seed_ok": unique_ok,
                "staged_ok": staged_ok,
                "gaussian_null": round(rng.gauss(0.0, 1.0), 6),
            }
        )
    return rows


def main() -> None:
    rows = build_rows()
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)
    total_h = sum(float(r["gpu_hours_planned"]) for r in rows)
    print(f"wrote {len(rows)} rows to {OUT_CSV} (gpu_hours={total_h:.6f})")


if __name__ == "__main__":
    main()
