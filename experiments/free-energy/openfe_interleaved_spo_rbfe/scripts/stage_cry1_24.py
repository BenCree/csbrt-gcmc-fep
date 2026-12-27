#!/usr/bin/env python3
"""Stage the 8-edge prospective CRY1 star map (KL001 hub, cry1_7dli) x 3 replicates = 24 tasks.

Reads strictly from the primary release archive
`deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` and emits a validated
staging manifest without fabricating any RBFE ddG outputs.

Intentional charge exclusions (documented for chg_diff == 0 relative to neutral KL001):
  - ITBM_13188 (ligand_charge_e = +1)
  - ITBM_31109 (ligand_charge_e = +1)
  - ITBM_31978 (ligand_charge_e = -1)
  - ITBM_32191 (ligand_charge_e = +2)
All four are verified programmatically against `stage3_water_scored_candidates.csv`.
"""

from __future__ import annotations

import argparse
import csv
import io
import math
import zipfile
from pathlib import Path

EXP_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = Path(__file__).resolve().parents[4]
DEFAULT_ZIP = REPO_ROOT / "deliverables" / "cry1_cry2_paper_deck_and_data_2026-12-23.zip"
DEFAULT_OUT = EXP_DIR / "data" / "cry1_24_tasks.csv"

ZIP_PREFIX = "data/experiments"
PARETO_PATH = (
    f"{ZIP_PREFIX}/cry1_cry2_pdb_only_water_and_prolif_leads/data/"
    "pdb_dual_isoform_minimax_pareto_shortlist.csv"
)
TOP10_PATH = (
    f"{ZIP_PREFIX}/cry1_cry2_pdb_only_water_and_prolif_leads/data/"
    "pdb_cry1_three_top10_lists.csv"
)
SCORED_PATH = (
    f"{ZIP_PREFIX}/cry1_cry2_pdb_only_water_and_prolif_leads/data/"
    "pdb_cry1_candidates_scored.csv"
)
STRUCTURES_PATH = (
    f"{ZIP_PREFIX}/cry1_cry2_pdb_only_water_and_prolif_leads/data/"
    "pdb_only_structures_18.csv"
)
STAGE3_WATER_PATH = (
    f"{ZIP_PREFIX}/cry1_cry2_itbm_water_leads/data/"
    "stage3_water_scored_candidates.csv"
)
STAGED_COHORT_PATH = (
    f"{ZIP_PREFIX}/cry1_cry2_top6_assay_leads_spo_md/data/"
    "staged_cohort_12.csv"
)

HUB_LIGAND = "KL001"
STRUCTURE_ID = "cry1_7dli"
RCSB_PDB_CODE = "7DLI"
ISOFORM = "CRY1"
STAGE = "stage3b_cry1_7dli"

# Disjoint seed namespace from Hsp90 and CRY2.
RUN_SEED_BASE = 300_200_000
GCMC_SEED_BASE = 300_210_000

REPLICATES = (1, 2, 3)

# Exact 8 neutral (ligand_charge_e == 0), strictly cry1_7dli PDB-only leads.
# Tuple format: (compound_id, selection_source, shared_dual_isoform, top10_slot_id_or_None)
SELECTED_LEADS = (
    ("ITBM_12395", "minimax_pareto_shortlist", 1, None),
    ("ITBM_04960", "minimax_pareto_shortlist", 1, None),
    ("ITBM_12844", "minimax_pareto_shortlist", 1, None),
    ("ITBM_05169", "cry1_network_01", 0, "cry1_network_01"),
    ("ITBM_07761", "cry1_prolif_mimic_01", 0, "cry1_prolif_mimic_01"),
    ("ITBM_11412", "cry1_labile_replacement_02", 0, "cry1_labile_replacement_02"),
    ("ITBM_12774", "cry1_top3_assay_rank2", 0, None),
    ("ITBM_07686", "cry1_network_08_top3_assay_rank3", 0, "cry1_network_08"),
)

# Charged nominated leads intentionally excluded to preserve chg_diff == 0 vs KL001.
EXCLUDED_CHARGED_LEADS = {
    "ITBM_13188": 1,
    "ITBM_31109": 1,
    "ITBM_31978": -1,
    "ITBM_32191": 2,
}

# Cross-check expectations from staged_cohort_12.csv (CRY1 / cry1_7dli).
STAGED_COHORT_EXPECTED_RANKS = {
    "KL001": ("crystal_control", 6, 1),
    "ITBM_12774": ("top3_assay", 2, 0),
    "ITBM_07686": ("top3_assay", 3, 0),
}

INITIAL_LAMBDA_WINDOWS = 11
ADAPTIVE_LAMBDA_ENABLED = 1
TARGET_BP4_SWAP_MIN = "0.30"

GRES_GPU = 1
WALL_SECONDS_2P5NS = 14400.0
GPU_HOURS_2P5NS = 4.0
WALL_SECONDS_5NS = 28800.0
GPU_HOURS_5NS = 8.0
EXPECTED_TOTAL_GPU_HOURS_2P5NS = 96.0
EXPECTED_TOTAL_GPU_HOURS_5NS = 192.0

COLUMNS = [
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


def _read_zip_csv(zf: zipfile.ZipFile, member: str) -> list[dict[str, str]]:
    with zf.open(member) as fh:
        text = io.TextIOWrapper(fh, encoding="utf-8", newline="")
        return list(csv.DictReader(text))


def _parse_finite_float(raw: str, label: str) -> float:
    text = raw.strip()
    if text == "" or text.lower() == "nan":
        raise ValueError(f"Empty or NaN numeric value for {label}: {raw!r}")
    val = float(text)
    if not math.isfinite(val):
        raise ValueError(f"Non-finite numeric value for {label}: {raw!r}")
    return val


def build_rows(zip_path: Path) -> list[dict[str, str | int | float]]:
    if not zip_path.is_file():
        raise FileNotFoundError(f"Archive not found: {zip_path}")

    with zipfile.ZipFile(zip_path, "r") as zf:
        structures = _read_zip_csv(zf, STRUCTURES_PATH)
        pareto_rows = _read_zip_csv(zf, PARETO_PATH)
        top10_rows = _read_zip_csv(zf, TOP10_PATH)
        scored_rows = _read_zip_csv(zf, SCORED_PATH)
        stage3_rows = _read_zip_csv(zf, STAGE3_WATER_PATH)
        cohort_rows = _read_zip_csv(zf, STAGED_COHORT_PATH)

    # 1. Verify strictly PDB-only cry1_7dli structure entry for KL001.
    struct_by_id = {r["structure_id"]: r for r in structures}
    if STRUCTURE_ID not in struct_by_id:
        raise ValueError(f"Structure {STRUCTURE_ID} missing from {STRUCTURES_PATH}")
    srow = struct_by_id[STRUCTURE_ID]
    assert srow["rcsb_pdb_code"] == RCSB_PDB_CODE, srow
    assert srow["isoform"] == ISOFORM, srow
    assert srow["ligand"] == HUB_LIGAND, srow
    assert int(srow["accepted_rcsb_pdb_ok"]) == 1, srow
    assert int(srow["is_cry2"]) == 0, srow

    # 2. Index CRY1/cry1_7dli records from primary tables.
    pareto_by_id = {r["compound_id"]: r for r in pareto_rows}
    top10_by_slot = {
        r["slot_id"]: r
        for r in top10_rows
        if r["isoform"] == ISOFORM and r["structure_id"] == STRUCTURE_ID
    }
    scored_by_id = {
        r["compound_id"]: r
        for r in scored_rows
        if r["isoform"] == ISOFORM and r["structure_id"] == STRUCTURE_ID
    }
    stage3_cry1_by_id = {
        r["compound_id"]: r
        for r in stage3_rows
        if r["isoform"] == ISOFORM
    }
    cohort_cry1_by_id = {
        r["compound_id"]: r
        for r in cohort_rows
        if r["isoform"] == ISOFORM
    }

    # 3. Verify excluded charged nominated leads genuinely carry non-zero charges.
    for cid, expected_q in EXCLUDED_CHARGED_LEADS.items():
        if cid not in stage3_cry1_by_id:
            raise ValueError(f"Excluded charged lead {cid} missing from CRY1 stage3 table")
        actual_q = int(float(stage3_cry1_by_id[cid]["ligand_charge_e"]))
        assert actual_q == expected_q and actual_q != 0, (
            f"Unexpected charge for excluded lead {cid}: {actual_q} != {expected_q}"
        )

    # 4. Cross-check KL001, ITBM_12774, and ITBM_07686 against staged_cohort_12.csv.
    for cid, (exp_role, exp_rank, exp_ctrl) in STAGED_COHORT_EXPECTED_RANKS.items():
        if cid not in cohort_cry1_by_id:
            raise ValueError(f"{cid} missing from CRY1 rows of {STAGED_COHORT_PATH}")
        crow = cohort_cry1_by_id[cid]
        assert crow["structure_id"] == STRUCTURE_ID, crow
        assert crow["cohort_role"] == exp_role, crow
        assert int(crow["rank_in_isoform"]) == exp_rank, crow
        assert int(crow["is_crystal_control"]) == exp_ctrl, crow
        assert int(float(crow["ligand_charge_e"])) == 0, crow

    hub_charge_e = int(float(cohort_cry1_by_id[HUB_LIGAND]["ligand_charge_e"]))
    assert hub_charge_e == 0

    # 5. Validate each of the 8 selected leads and expand x 3 replicates = 24 tasks.
    wall_div_2p5 = WALL_SECONDS_2P5NS / 3600.0
    wall_div_5 = WALL_SECONDS_5NS / 3600.0
    assert math.isclose(wall_div_2p5, GPU_HOURS_2P5NS, abs_tol=1e-12)
    assert math.isclose(wall_div_5, GPU_HOURS_5NS, abs_tol=1e-12)

    seen_run_seeds: set[int] = set()
    seen_gcmc_seeds: set[int] = set()
    seen_task_ids: set[str] = set()
    rows: list[dict[str, str | int | float]] = []

    for edge_index, (cid, selection_source, shared_dual_isoform, top10_slot) in enumerate(
        SELECTED_LEADS
    ):
        assert cid not in EXCLUDED_CHARGED_LEADS, cid
        assert cid in scored_by_id, f"{cid} missing from {SCORED_PATH} ({STRUCTURE_ID})"
        assert cid in stage3_cry1_by_id, f"{cid} missing from {STAGE3_WATER_PATH} ({ISOFORM})"

        sc_row = scored_by_id[cid]
        s3_row = stage3_cry1_by_id[cid]

        assert sc_row["structure_id"] == STRUCTURE_ID, sc_row
        assert s3_row["structure_id"] == STRUCTURE_ID, s3_row
        assert int(sc_row["posebusters_clean_ok"]) == 1, sc_row
        assert int(sc_row["w01_w02_preserved_ok"]) == 1, sc_row

        ligand_b_charge_e = int(float(s3_row["ligand_charge_e"]))
        assert ligand_b_charge_e == 0, f"Non-zero charge for {cid}: {ligand_b_charge_e}"
        chg_diff = ligand_b_charge_e - hub_charge_e
        assert chg_diff == 0

        if shared_dual_isoform == 1:
            assert cid in pareto_by_id, f"{cid} missing from {PARETO_PATH}"
            prow = pareto_by_id[cid]
            assert prow["cry1_structure_id"] == STRUCTURE_ID, prow
            assert int(prow["n_heavy"]) == int(sc_row["n_heavy"]), (prow, sc_row)
            assert math.isclose(
                _parse_finite_float(prow["cry1_hydrated_gain_kcal"], f"{cid}.pareto_gain"),
                _parse_finite_float(sc_row["hydrated_vs_dry_gain_kcal"], f"{cid}.scored_gain"),
                abs_tol=1e-4,
            )
            assert math.isclose(
                _parse_finite_float(prow["cry1_prolif_ifp_tanimoto"], f"{cid}.pareto_ifp"),
                _parse_finite_float(sc_row["prolif_ifp_tanimoto"], f"{cid}.scored_ifp"),
                abs_tol=1e-6,
            )

        if top10_slot is not None:
            assert top10_slot in top10_by_slot, f"Slot {top10_slot} missing from {TOP10_PATH}"
            trow = top10_by_slot[top10_slot]
            assert trow["compound_id"] == cid, trow
            assert trow["structure_id"] == STRUCTURE_ID, trow
            assert int(trow["n_heavy"]) == int(sc_row["n_heavy"]), (trow, sc_row)
            assert math.isclose(
                _parse_finite_float(trow["hydrated_vs_dry_gain_kcal"], f"{cid}.top10_gain"),
                _parse_finite_float(sc_row["hydrated_vs_dry_gain_kcal"], f"{cid}.scored_gain"),
                abs_tol=1e-4,
            )
            assert math.isclose(
                _parse_finite_float(trow["prolif_ifp_tanimoto"], f"{cid}.top10_ifp"),
                _parse_finite_float(sc_row["prolif_ifp_tanimoto"], f"{cid}.scored_ifp"),
                abs_tol=1e-6,
            )

        n_heavy_b = int(sc_row["n_heavy"])
        assert n_heavy_b == int(s3_row["n_heavy"]), (sc_row, s3_row)

        gain_str = sc_row["hydrated_vs_dry_gain_kcal"].strip()
        gain_val = _parse_finite_float(gain_str, f"{cid}.hydrated_vs_dry_gain_kcal")
        s3_gain_val = _parse_finite_float(
            s3_row["hydrated_vs_dry_gain_kcal"], f"{cid}.stage3_gain"
        )
        assert math.isclose(gain_val, s3_gain_val, abs_tol=1e-4), (gain_val, s3_gain_val)

        ifp_str = sc_row["prolif_ifp_tanimoto"].strip()
        ifp_val = _parse_finite_float(ifp_str, f"{cid}.prolif_ifp_tanimoto")
        assert 0.0 <= ifp_val <= 1.0, (cid, ifp_val)

        if cid in cohort_cry1_by_id:
            assert n_heavy_b == int(cohort_cry1_by_id[cid]["n_heavy"]), (cid, n_heavy_b)

        edge_id = f"cry1_{HUB_LIGAND}__to__{cid}"
        for replicate in REPLICATES:
            task_id = f"cry1_f3_e{edge_index:02d}_r{replicate}"
            run_seed = RUN_SEED_BASE + edge_index * 10 + replicate
            gcmc_seed = GCMC_SEED_BASE + edge_index * 10 + replicate

            assert task_id not in seen_task_ids
            assert run_seed not in seen_run_seeds
            assert gcmc_seed not in seen_gcmc_seeds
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
                    "ligand_b": cid,
                    "hub_structure_id": STRUCTURE_ID,
                    "ligand_b_structure_id": STRUCTURE_ID,
                    "rcsb_pdb_code": RCSB_PDB_CODE,
                    "selection_source": selection_source,
                    "shared_dual_isoform": shared_dual_isoform,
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
                    "hydrated_vs_dry_gain_kcal": gain_str,
                    "prolif_ifp_tanimoto": ifp_str,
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
                }
            )

    assert len(rows) == 24, f"Expected 24 rows, got {len(rows)}"
    assert seen_run_seeds.isdisjoint(seen_gcmc_seeds), "run_seed and gcmc_seed collide"
    total_2p5 = sum(float(r["gpu_hours_2p5ns"]) for r in rows)
    total_5 = sum(float(r["gpu_hours_5ns"]) for r in rows)
    assert math.isclose(total_2p5, EXPECTED_TOTAL_GPU_HOURS_2P5NS, abs_tol=1e-9), total_2p5
    assert math.isclose(total_5, EXPECTED_TOTAL_GPU_HOURS_5NS, abs_tol=1e-9), total_5

    for i, row in enumerate(rows):
        assert list(row.keys()) == COLUMNS
        for col, val in row.items():
            s = str(val).strip()
            assert s != "" and s.lower() != "nan", f"Row {i} col {col} empty/NaN: {val!r}"

    return rows


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Stage 8-edge x 3-replicate prospective CRY1 (cry1_7dli) RBFE tasks."
    )
    parser.add_argument("--zip", type=Path, default=DEFAULT_ZIP, help="Source release zip archive")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Output CSV path")
    args = parser.parse_args()

    rows = build_rows(args.zip)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    total_2p5 = sum(float(r["gpu_hours_2p5ns"]) for r in rows)
    total_5 = sum(float(r["gpu_hours_5ns"]) for r in rows)
    print(
        f"Wrote {len(rows)} rows ({len(SELECTED_LEADS)} edges x {len(REPLICATES)} replicates) "
        f"to {args.out} | total_2p5ns={total_2p5:.1f} GPU-h | total_5ns={total_5:.1f} GPU-h"
    )


if __name__ == "__main__":
    main()
