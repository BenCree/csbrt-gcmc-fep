#!/usr/bin/env python3
"""Stage the 8-edge prospective CRY2 star map (SHP656 hub x 8 neutral leads x 3 reps = 24 tasks).

Reads strictly from the provenance zip
``deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip`` without fabricating any
RBFE ddG outputs. Only stdlib modules are required so the script runs cleanly in any
Python 3 environment and directly from Snakemake (``--out data/cry2_24_tasks.csv``).

Charge-neutrality exclusion note:
    Charged nominated CRY2 leads—specifically ``ITBM_13188`` (+1, minimax Pareto rank 1),
    ``ITBM_11435`` (+1, ``cry2_network_07`` / ``staged_cohort_12`` rank 5), and
    ``ITBM_13863`` (+1, ``staged_cohort_12`` rank 4)—are intentionally excluded so that
    every staged edge maintains ``chg_diff == 0`` relative to neutral hub ``SHP656`` (0).
    This avoids alchemical net-charge perturbation artifacts during HREX + SPO-GCMC RBFE.

Structure-provenance note:
    All 8 edges use strictly accepted RCSB PDB-only CRY2 structures in the ``Trp417-in``
    conformation: ``cry2_7v8z`` (7V8Z, hub SHP656 and 7 ligands) and ``cry2_7ej9``
    (7EJ9, ``ITBM_15704``, flagged with ``cross_structure_alignment = 1`` relative to 7V8Z).
"""

from __future__ import annotations

import argparse
import csv
import io
import math
import zipfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[4]
DEFAULT_ZIP = REPO_ROOT / "deliverables" / "cry1_cry2_paper_deck_and_data_2026-12-23.zip"
DEFAULT_OUT = Path("data/cry2_24_tasks.csv")

ZIP_PATHS = {
    "shortlist": (
        "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/"
        "pdb_dual_isoform_minimax_pareto_shortlist.csv"
    ),
    "top10": (
        "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/"
        "pdb_cry2_three_top10_lists.csv"
    ),
    "scored": (
        "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/"
        "pdb_cry2_candidates_scored.csv"
    ),
    "structures": (
        "data/experiments/cry1_cry2_pdb_only_water_and_prolif_leads/data/"
        "pdb_only_structures_18.csv"
    ),
    "stage3_charges": (
        "data/experiments/cry1_cry2_itbm_water_leads/data/"
        "stage3_water_scored_candidates.csv"
    ),
    "staged_cohort": (
        "data/experiments/cry1_cry2_top6_assay_leads_spo_md/data/"
        "staged_cohort_12.csv"
    ),
}

FIELDNAMES = [
    "task_id",
    "stage",
    "isoform",
    "edge_index",
    "edge_id",
    "hub_ligand",
    "ligand_b",
    "hub_structure_id",
    "ligand_b_structure_id",
    "rcsb_pdb_code",
    "cross_structure_alignment",
    "selection_source",
    "shared_dual_isoform",
    "replicate",
    "run_seed",
    "gcmc_seed",
    "hub_charge_e",
    "ligand_b_charge_e",
    "chg_diff",
    "zero_charge_ok",
    "pdb_only_ok",
    "initial_lambda_windows",
    "adaptive_lambda_enabled",
    "target_bp4_swap_min",
    "n_heavy_b",
    "hydrated_vs_dry_gain_kcal",
    "prolif_ifp_tanimoto",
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
]

STAGE = "stage3b_cry2_7v8z_7ej9"
ISOFORM = "CRY2"
HUB_LIGAND = "SHP656"
HUB_STRUCTURE_ID = "cry2_7v8z"
ALLOWED_STRUCTURES = {"cry2_7v8z", "cry2_7ej9"}
REPLICATES = (1, 2, 3)

# Disjoint seed namespace from Hsp90 and CRY1.
RUN_SEED_BASE = 300_300_000
GCMC_SEED_BASE = 300_310_000

INITIAL_LAMBDA_WINDOWS = 11
ADAPTIVE_LAMBDA_ENABLED = 1
TARGET_BP4_SWAP_MIN = "0.30"

GRES_GPU = 1
WALL_SECONDS_2P5NS = 14400.0
GPU_HOURS_2P5NS = 4.0
WALL_SECONDS_5NS = 28800.0
GPU_HOURS_5NS = 8.0
EXPECTED_TOTAL_GPU_H_2P5NS = 96.0
EXPECTED_TOTAL_GPU_H_5NS = 192.0

# Exact 8 neutral CRY2 leads in edge_index order 0..7.
# Excluded charged nominated leads (verified below): ITBM_13188 (+1), ITBM_11435 (+1), ITBM_13863 (+1).
SELECTED_LEADS = [
    ("ITBM_12395", "minimax_pareto_shortlist", "cry2_7v8z", 1),
    ("ITBM_04960", "minimax_pareto_shortlist", "cry2_7v8z", 1),
    ("ITBM_12844", "minimax_pareto_shortlist", "cry2_7v8z", 1),
    ("ITBM_12687", "cry2_network_01", "cry2_7v8z", 0),
    ("ITBM_33046", "cry2_network_02", "cry2_7v8z", 0),
    ("ITBM_06939", "cry2_prolif_mimic_01", "cry2_7v8z", 0),
    ("ITBM_09932", "cry2_top3_assay_rank3", "cry2_7v8z", 0),
    ("ITBM_15704", "cry2_network_08_top3_assay_rank1", "cry2_7ej9", 0),
]
EXCLUDED_CHARGED_LEADS = ("ITBM_13188", "ITBM_11435", "ITBM_13863")


def _read_zip_csv(zf: zipfile.ZipFile, member: str) -> list[dict[str, str]]:
    with zf.open(member, "r") as fh:
        text = io.TextIOWrapper(fh, encoding="utf-8", newline="")
        return list(csv.DictReader(text))


def _parse_finite_float(raw: str, label: str) -> float:
    val = float(raw)
    if not math.isfinite(val):
        raise ValueError(f"Non-finite float for {label}: {raw!r}")
    return val


def _parse_int(raw: str, label: str) -> int:
    fval = _parse_finite_float(raw, label)
    ival = int(round(fval))
    if not math.isclose(fval, ival, abs_tol=1e-9):
        raise ValueError(f"Expected integer value for {label}, got {raw!r}")
    return ival


def build_rows(zip_path: Path) -> list[dict[str, object]]:
    if not zip_path.is_file():
        raise FileNotFoundError(f"Source zip not found: {zip_path}")

    with zipfile.ZipFile(zip_path, "r") as zf:
        shortlist_rows = _read_zip_csv(zf, ZIP_PATHS["shortlist"])
        top10_rows = _read_zip_csv(zf, ZIP_PATHS["top10"])
        scored_rows = _read_zip_csv(zf, ZIP_PATHS["scored"])
        structure_rows = _read_zip_csv(zf, ZIP_PATHS["structures"])
        stage3_rows = _read_zip_csv(zf, ZIP_PATHS["stage3_charges"])
        cohort_rows = _read_zip_csv(zf, ZIP_PATHS["staged_cohort"])

    # 1. Verify PDB-only structures and Trp417-in conformation.
    structures = {r["structure_id"]: r for r in structure_rows}
    for sid in sorted(ALLOWED_STRUCTURES):
        if sid not in structures:
            raise ValueError(f"Missing structure {sid} in pdb_only_structures_18.csv")
        sr = structures[sid]
        if (
            sr["isoform"] != ISOFORM
            or _parse_int(sr["is_cry2"], f"{sid}.is_cry2") != 1
            or _parse_int(sr["accepted_rcsb_pdb_ok"], f"{sid}.accepted_rcsb_pdb_ok") != 1
            or sr["trp_rotamer"] != "Trp417-in"
        ):
            raise ValueError(f"Structure {sid} failed PDB-only CRY2 Trp417-in check: {sr}")
    if structures[HUB_STRUCTURE_ID]["ligand"] != HUB_LIGAND:
        raise ValueError(
            f"Expected {HUB_STRUCTURE_ID} crystal ligand {HUB_LIGAND}, "
            f"got {structures[HUB_STRUCTURE_ID]['ligand']}"
        )

    # 2. Index remaining source tables.
    shortlist_by_id = {r["compound_id"]: r for r in shortlist_rows}
    top10_by_slot = {r["slot_id"]: r for r in top10_rows}
    scored_by_id = {r["compound_id"]: r for r in scored_rows if r["isoform"] == ISOFORM}
    stage3_cry2 = {r["compound_id"]: r for r in stage3_rows if r["isoform"] == ISOFORM}
    cohort_cry2 = {r["compound_id"]: r for r in cohort_rows if r["isoform"] == ISOFORM}

    # 3. Verify excluded charged nominated leads really carry non-zero charge (+1).
    for cid in EXCLUDED_CHARGED_LEADS:
        chg = _parse_int(stage3_cry2[cid]["ligand_charge_e"], f"stage3[{cid}].ligand_charge_e")
        if chg != 1:
            raise ValueError(f"Expected excluded lead {cid} to have charge +1, got {chg}")
        if cid in cohort_cry2:
            c_chg = _parse_int(cohort_cry2[cid]["ligand_charge_e"], f"cohort[{cid}].ligand_charge_e")
            if c_chg != chg:
                raise ValueError(f"Charge mismatch for excluded lead {cid}: {c_chg} vs {chg}")

    # 4. Cross-check hub SHP656 charge == 0 and structure == cry2_7v8z.
    hub_row = cohort_cry2[HUB_LIGAND]
    hub_charge_e = _parse_int(hub_row["ligand_charge_e"], f"cohort[{HUB_LIGAND}].ligand_charge_e")
    if hub_charge_e != 0 or hub_row["structure_id"] != HUB_STRUCTURE_ID:
        raise ValueError(f"Hub {HUB_LIGAND} failed neutrality/structure check: {hub_row}")

    # 5. Cross-check staged_cohort_12 charge == 0 for ITBM_09932 and ITBM_15704.
    for cid, expected_rank, expected_sid in (
        ("ITBM_09932", 3, "cry2_7v8z"),
        ("ITBM_15704", 1, "cry2_7ej9"),
    ):
        cr = cohort_cry2[cid]
        if (
            _parse_int(cr["ligand_charge_e"], f"cohort[{cid}].ligand_charge_e") != 0
            or cr["cohort_role"] != "top3_assay"
            or _parse_int(cr["rank_in_isoform"], f"cohort[{cid}].rank_in_isoform") != expected_rank
            or cr["structure_id"] != expected_sid
        ):
            raise ValueError(f"staged_cohort_12 cross-check failed for {cid}: {cr}")

    # 6. Verify selection sources across shortlist and top10 lists.
    for cid in ("ITBM_12395", "ITBM_04960", "ITBM_12844"):
        sr = shortlist_by_id[cid]
        if sr["cry2_structure_id"] != "cry2_7v8z":
            raise ValueError(f"Unexpected shortlist structure for {cid}: {sr}")
    for slot_id, expected_cid, expected_sid in (
        ("cry2_network_01", "ITBM_12687", "cry2_7v8z"),
        ("cry2_network_02", "ITBM_33046", "cry2_7v8z"),
        ("cry2_prolif_mimic_01", "ITBM_06939", "cry2_7v8z"),
        ("cry2_network_08", "ITBM_15704", "cry2_7ej9"),
    ):
        tr = top10_by_slot[slot_id]
        if tr["compound_id"] != expected_cid or tr["structure_id"] != expected_sid:
            raise ValueError(f"top10 slot {slot_id} mismatch: {tr}")

    # 7. Build 24 task rows (8 edges x 3 replicates).
    rows: list[dict[str, object]] = []
    seen_run_seeds: set[int] = set()
    seen_gcmc_seeds: set[int] = set()
    seen_task_ids: set[str] = set()

    wall_div_2p5 = WALL_SECONDS_2P5NS / 3600.0
    wall_div_5 = WALL_SECONDS_5NS / 3600.0
    guard8_ok = int(
        math.isclose(wall_div_2p5, GPU_HOURS_2P5NS * GRES_GPU, abs_tol=1e-9)
        and math.isclose(wall_div_5, GPU_HOURS_5NS * GRES_GPU, abs_tol=1e-9)
    )
    if guard8_ok != 1:
        raise ValueError("Guard-8 wall-time to GPU-hour reconciliation failed")

    for edge_index, (ligand_b, selection_source, expected_sid, shared_dual) in enumerate(SELECTED_LEADS):
        if expected_sid not in ALLOWED_STRUCTURES:
            raise ValueError(f"Structure {expected_sid} not in {sorted(ALLOWED_STRUCTURES)}")

        scored = scored_by_id[ligand_b]
        s3 = stage3_cry2[ligand_b]
        if scored["structure_id"] != expected_sid or s3["structure_id"] != expected_sid:
            raise ValueError(
                f"Structure mismatch for {ligand_b}: expected {expected_sid}, "
                f"scored={scored['structure_id']}, stage3={s3['structure_id']}"
            )

        ligand_b_charge_e = _parse_int(s3["ligand_charge_e"], f"stage3[{ligand_b}].ligand_charge_e")
        chg_diff = ligand_b_charge_e - hub_charge_e
        if ligand_b_charge_e != 0 or chg_diff != 0:
            raise ValueError(f"Non-zero charge for {ligand_b}: ligand={ligand_b_charge_e}, diff={chg_diff}")

        n_heavy_b = _parse_int(scored["n_heavy"], f"scored[{ligand_b}].n_heavy")
        s3_n_heavy = _parse_int(s3["n_heavy"], f"stage3[{ligand_b}].n_heavy")
        if n_heavy_b != s3_n_heavy:
            raise ValueError(f"n_heavy mismatch for {ligand_b}: scored={n_heavy_b}, stage3={s3_n_heavy}")
        if ligand_b in cohort_cry2:
            c_n_heavy = _parse_int(cohort_cry2[ligand_b]["n_heavy"], f"cohort[{ligand_b}].n_heavy")
            if c_n_heavy != n_heavy_b:
                raise ValueError(f"cohort n_heavy mismatch for {ligand_b}: {c_n_heavy} vs {n_heavy_b}")

        hydrated_gain_str = scored["hydrated_vs_dry_gain_kcal"]
        prolif_tan_str = scored["prolif_ifp_tanimoto"]
        _parse_finite_float(hydrated_gain_str, f"scored[{ligand_b}].hydrated_vs_dry_gain_kcal")
        _parse_finite_float(prolif_tan_str, f"scored[{ligand_b}].prolif_ifp_tanimoto")

        # Cross-check shortlist / top10 metric consistency where present.
        if shared_dual == 1:
            sl = shortlist_by_id[ligand_b]
            if not math.isclose(
                float(sl["cry2_hydrated_gain_kcal"]), float(hydrated_gain_str), abs_tol=1e-4
            ):
                raise ValueError(f"Shortlist hydrated gain mismatch for {ligand_b}")
            if not math.isclose(
                float(sl["cry2_prolif_ifp_tanimoto"]), float(prolif_tan_str), abs_tol=1e-6
            ):
                raise ValueError(f"Shortlist ProLIF Tanimoto mismatch for {ligand_b}")
        if ligand_b in {r["compound_id"] for r in top10_rows}:
            trow = next(r for r in top10_rows if r["compound_id"] == ligand_b)
            if not math.isclose(
                float(trow["hydrated_vs_dry_gain_kcal"]), float(hydrated_gain_str), abs_tol=1e-4
            ):
                raise ValueError(f"top10 hydrated gain mismatch for {ligand_b}")
            if not math.isclose(
                float(trow["prolif_ifp_tanimoto"]), float(prolif_tan_str), abs_tol=1e-6
            ):
                raise ValueError(f"top10 ProLIF Tanimoto mismatch for {ligand_b}")

        rcsb_pdb_code = structures[expected_sid]["rcsb_pdb_code"]
        cross_align = 1 if expected_sid != HUB_STRUCTURE_ID else 0
        edge_id = f"cry2_{HUB_LIGAND}__to__{ligand_b}"

        for replicate in REPLICATES:
            task_id = f"cry2_f3_e{edge_index:02d}_r{replicate}"
            run_seed = RUN_SEED_BASE + edge_index * 10 + replicate
            gcmc_seed = GCMC_SEED_BASE + edge_index * 10 + replicate
            if task_id in seen_task_ids or run_seed in seen_run_seeds or gcmc_seed in seen_gcmc_seeds:
                raise ValueError(f"Duplicate task_id or seed for {task_id}")
            seen_task_ids.add(task_id)
            seen_run_seeds.add(run_seed)
            seen_gcmc_seeds.add(gcmc_seed)

            rows.append(
                {
                    "task_id": task_id,
                    "stage": STAGE,
                    "isoform": ISOFORM,
                    "edge_index": edge_index,
                    "edge_id": edge_id,
                    "hub_ligand": HUB_LIGAND,
                    "ligand_b": ligand_b,
                    "hub_structure_id": HUB_STRUCTURE_ID,
                    "ligand_b_structure_id": expected_sid,
                    "rcsb_pdb_code": rcsb_pdb_code,
                    "cross_structure_alignment": cross_align,
                    "selection_source": selection_source,
                    "shared_dual_isoform": shared_dual,
                    "replicate": replicate,
                    "run_seed": run_seed,
                    "gcmc_seed": gcmc_seed,
                    "hub_charge_e": hub_charge_e,
                    "ligand_b_charge_e": ligand_b_charge_e,
                    "chg_diff": chg_diff,
                    "zero_charge_ok": 1,
                    "pdb_only_ok": 1,
                    "initial_lambda_windows": INITIAL_LAMBDA_WINDOWS,
                    "adaptive_lambda_enabled": ADAPTIVE_LAMBDA_ENABLED,
                    "target_bp4_swap_min": TARGET_BP4_SWAP_MIN,
                    "n_heavy_b": n_heavy_b,
                    "hydrated_vs_dry_gain_kcal": hydrated_gain_str,
                    "prolif_ifp_tanimoto": prolif_tan_str,
                    "gres_gpu": GRES_GPU,
                    "wall_seconds_2p5ns": f"{WALL_SECONDS_2P5NS:.1f}",
                    "gpu_hours_2p5ns": f"{GPU_HOURS_2P5NS:.1f}",
                    "wall_div_3600_2p5ns": f"{wall_div_2p5:.1f}",
                    "wall_seconds_5ns": f"{WALL_SECONDS_5NS:.1f}",
                    "gpu_hours_5ns": f"{GPU_HOURS_5NS:.1f}",
                    "wall_div_3600_5ns": f"{wall_div_5:.1f}",
                    "guard8_reconciled_ok": guard8_ok,
                    "unique_seed_ok": 1,
                    "staged_ok": 1,
                }
            )

    # 8. Final table-level assertions.
    assert len(rows) == 24, f"Expected 24 rows, got {len(rows)}"
    assert len(seen_run_seeds) == 24 and len(seen_gcmc_seeds) == 24
    assert seen_run_seeds.isdisjoint(seen_gcmc_seeds)
    total_2p5 = sum(float(r["gpu_hours_2p5ns"]) for r in rows)
    total_5 = sum(float(r["gpu_hours_5ns"]) for r in rows)
    assert math.isclose(total_2p5, EXPECTED_TOTAL_GPU_H_2P5NS, abs_tol=1e-9), total_2p5
    assert math.isclose(total_5, EXPECTED_TOTAL_GPU_H_5NS, abs_tol=1e-9), total_5
    for r in rows:
        for col in FIELDNAMES:
            val = str(r[col]).strip()
            if not val or val.lower() in {"nan", "none", "null", "inf", "-inf"}:
                raise ValueError(f"Empty/NaN cell in {r['task_id']}.{col}: {r[col]!r}")
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Stage 8-edge prospective CRY2 SHP656 star map (24 tasks) from provenance zip."
    )
    parser.add_argument("--zip", type=Path, default=DEFAULT_ZIP, help="Path to source provenance zip.")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Output CSV path.")
    args = parser.parse_args()

    rows = build_rows(args.zip)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDNAMES, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    total_2p5 = sum(float(r["gpu_hours_2p5ns"]) for r in rows)
    total_5 = sum(float(r["gpu_hours_5ns"]) for r in rows)
    print(
        f"Wrote {len(rows)} rows to {args.out} "
        f"(8 edges x 3 reps; total={total_2p5:.1f} GPU-h @2.5ns, {total_5:.1f} GPU-h @5ns)"
    )


if __name__ == "__main__":
    main()
