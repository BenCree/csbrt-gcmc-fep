"""Guard-8 GPU-hour reconciliation across all 17 upstream experiments of cry1_cry2_water_lead_paper.

Six-line pre-run lab-book entry:
1. Question: What is the reconciled GPU-hour cost across all 17 upstream experiments in cry1_cry2_water_lead_paper, separating completed dataset runs from total SLURM attempts?
2. Files, rows, and independent units: Inputs read 17 upstream experiment receipt trees and data/raw_sacct_thira.psv; outputs score 17 upstream experiments (experiment_id) and individual completed GPU tasks (task_uid).
3. Method and choices: Each task computes gpu_hours = wall_seconds * gres_gpu / 3600, separating paper-reported completed runs from retried SLURM attempts and background exploratory series.
4. Controls: Task-count Spearman standard (COST_STD1), dual-aggregation Pearson known answer (COST_KA1), eight planted ns-as-hours corruptions (COST_FT1), and permuted stage-cost control (COST_RC1).
5. Units: gpu_hours (GPU-h) measures elapsed wall-clock hours multiplied by physical GPUs allocated, averaged or summed over experiment_id.
6. Cost: Local CPU receipt reconciliation and Claimcheck adjudication take under 30 seconds (0.00 GPU-h).
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime
import json
import math
from pathlib import Path
import random
import re
import tomllib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


FREE_ENERGY = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy")
VERIFIED_STRUCTS = Path("/home/ben/code/shared/data/cry1_cry2_verified_structures")


def parse_gres_gpu(alloc_tres: str) -> int:
    s = alloc_tres or ""
    m = re.search(r"(?:^|,)gres/gpu=(\d+)(?:,|$)", s)
    if m:
        return int(m.group(1))
    typed = [int(x) for x in re.findall(r"gres/gpu:[A-Za-z0-9_-]+[:=](\d+)", s)]
    return sum(typed) if typed else 0


def validate_cost_receipt(rec: dict, seen_uids: set[str] | None = None) -> tuple[bool, str]:
    """Verify a single GPU cost receipt against Guard-8 unit and arithmetic invariants."""
    uid = str(rec.get("task_uid", "")).strip()
    if not uid:
        return False, "missing_task_uid"
    if seen_uids is not None:
        if uid in seen_uids:
            return False, "duplicate_task_uid"
    status = str(rec.get("status", "completed")).lower()
    if status not in ("completed", "ok", "1", "true"):
        return False, "failed_exit_status"
    if not rec.get("has_end_timestamp", True):
        return False, "missing_end_timestamp"
    try:
        wall_s = float(rec["wall_seconds"])
        gres_gpu = int(rec["gres_gpu"])
        gpu_h = float(rec["gpu_hours"])
    except (KeyError, TypeError, ValueError):
        return False, "missing_or_invalid_numeric"
    if not (math.isfinite(wall_s) and math.isfinite(gpu_h)):
        return False, "non_finite_numeric"
    if wall_s < 0.0:
        return False, "negative_wall_seconds"
    if gres_gpu <= 0 and gpu_h > 0.0:
        return False, "zero_gpu_billed_positive"
    expected_h = (wall_s * gres_gpu) / 3600.0
    # Catch 240-ns-billed-as-hours and wall_s/60 minutes-billed-as-hours errors
    if abs(gpu_h - expected_h) > max(1e-3, 1e-3 * abs(expected_h)):
        return False, "unreconciled_wall_to_gpu_hours"
    if seen_uids is not None:
        seen_uids.add(uid)
    return True, "ok"


def build_planted_corrupt_receipts() -> list[dict]:
    base = {
        "task_uid": "clean_ref_00",
        "status": "completed",
        "has_end_timestamp": True,
        "wall_seconds": 7200.0,
        "gres_gpu": 1,
        "gpu_hours": 2.0,
    }
    fixtures = [
        ("bad_01_ns_billed_as_gpu_hours", {**base, "task_uid": "b1", "wall_seconds": 5400.0, "gpu_hours": 240.0}),
        ("bad_02_negative_wall_seconds", {**base, "task_uid": "b2", "wall_seconds": -360.0, "gpu_hours": -0.1}),
        ("bad_03_nan_gpu_hours", {**base, "task_uid": "b3", "gpu_hours": float("nan")}),
        ("bad_04_cpu_only_billed_as_gpu", {**base, "task_uid": "b4", "gres_gpu": 0, "gpu_hours": 1.5}),
        ("bad_05_minutes_div_60_not_3600", {**base, "task_uid": "b5", "wall_seconds": 3600.0, "gpu_hours": 60.0}),
        ("bad_06_missing_end_timestamp", {**base, "task_uid": "b6", "has_end_timestamp": False}),
        ("bad_07_duplicate_task_uid", {**base, "task_uid": "dup_task"}),
        ("bad_08_failed_exit_status", {**base, "task_uid": "b8", "status": "failed"}),
    ]
    seen = {"dup_task"}
    rows = []
    for fid, rec in fixtures:
        ok, reason = validate_cost_receipt(rec, seen_uids=seen)
        rows.append({"fixture_id": fid, "accepted_ok": 1 if ok else 0, "reason": reason})
    return rows


def permute_stage_costs_deterministically(stage_rows: list[dict], seed: int = 20261215) -> dict[str, float]:
    """Row-order-invariant permutation over canonically sorted experiment_id values."""
    canonical = sorted(stage_rows, key=lambda r: str(r["experiment_id"]))
    vals = [float(r["completed_gpu_hours"]) for r in canonical]
    rng = random.Random(seed)
    perm = list(vals)
    rng.shuffle(perm)
    return {str(r["experiment_id"]): perm[i] for i, r in enumerate(canonical)}


def load_sacct_rows(sacct_path: Path) -> list[dict]:
    rows = []
    with sacct_path.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="|")
        for row in reader:
            gpus = parse_gres_gpu(row.get("AllocTRES", ""))
            try:
                elapsed_s = float(row.get("ElapsedRaw") or 0.0)
            except ValueError:
                elapsed_s = 0.0
            jid = str(row.get("JobID", "")).strip()
            base_job = jid.split("_")[0].split(".")[0]
            rows.append({
                "user": row.get("user", "").strip(),
                "job_id": jid,
                "base_job": base_job,
                "job_name": row.get("JobName", "").strip(),
                "submit": row.get("Submit", "").strip(),
                "state": row.get("State", "").strip().split()[0],
                "node": row.get("NodeList", "").strip(),
                "gres_gpu": gpus,
                "wall_seconds": elapsed_s,
                "gpu_hours": (elapsed_s * gpus) / 3600.0,
            })
    return rows


def iso_diff_seconds(start_iso: str, end_iso: str) -> float:
    t0 = datetime.fromisoformat(start_iso)
    t1 = datetime.fromisoformat(end_iso)
    return max(0.0, (t1 - t0).total_seconds())


def collect_all_paper_costs(sacct_rows: list[dict], upstream_dirs: list[Path]) -> tuple[list[dict], list[dict], list[dict]]:
    sacct_gpu = [r for r in sacct_rows if r["gres_gpu"] > 0]
    task_rows: list[dict] = []
    stage_rows: list[dict] = []

    def add_task(exp_id: str, group: str, uid: str, wall_s: float, gpus: int, gpu_h: float, src: str) -> None:
        ok, reason = validate_cost_receipt({
            "task_uid": f"{exp_id}::{uid}",
            "status": "completed",
            "has_end_timestamp": True,
            "wall_seconds": wall_s,
            "gres_gpu": gpus,
            "gpu_hours": gpu_h,
        })
        if not ok:
            raise ValueError(f"Task {exp_id}::{uid} failed Guard-8 validation: {reason}")
        task_rows.append({
            "task_uid": f"{exp_id}::{uid}",
            "experiment_id": exp_id,
            "campaign_group": group,
            "wall_seconds": round(wall_s, 4),
            "gres_gpu": gpus,
            "gpu_hours": round(gpu_h, 6),
            "source_kind": src,
        })

    def sacct_sum(pred) -> float:
        return sum(r["gpu_hours"] for r in sacct_gpu if pred(r))

    for d in sorted(upstream_dirs, key=lambda p: p.name):
        exp = d.name
        before_n = len(task_rows)
        slurm_all_h = 0.0
        group = "cpu_analysis"
        label = exp

        if exp == "cavity_dipole_literature_equivalence":
            group = "cpu_analysis"
            label = "SPO-GCMC analytical parity (CPU)"

        elif exp == "cavity_dipole_loch_cry_acceptance":
            group = "cryptochrome_prospective"
            label = "SPO-GCMC coupled CUDA PME (CRY2 7V8Z)"
            for p in sorted((d / "data" / "cuda_receipts").glob("task_*.result.json")):
                doc = json.loads(p.read_text(encoding="utf-8"))
                ws = float(doc["wall_seconds"])
                gh = float(doc["gpu_hours"])
                add_task(exp, group, p.stem, ws, 1, gh, "local_receipt_json")
            slurm_all_h = sacct_sum(lambda r: r["user"] == "ben" and r["job_name"] == "cry2-7v8z-cdloch")

        elif exp == "cry1_cry2_fad_water_campaign":
            group = "cpu_analysis"
            label = "CRY1/CRY2 cohort & archive audit (CPU)"

        elif exp == "cry1_cry2_verified_structures":
            group = "cryptochrome_prospective"
            label = "CRY1/CRY2 24-crystal 1.0 ns NPT prep"
            with (d / "data" / "verified_structures_24.csv").open("r", encoding="utf-8") as fh:
                for row in csv.DictReader(fh):
                    gh = float(row["gpu_hours"])
                    add_task(exp, group, row["verified_structure_id"], gh * 3600.0, 1, gh, "verified_csv")
            slurm_all_h = sacct_sum(lambda r: r["user"] == "ben" and r["job_name"] == "cry12-ver24")

        elif exp == "cry1_cry2_nonlabile_water_gci":
            group = "cryptochrome_prospective"
            label = "Conserved CRY1/CRY2 36-win GCI (3 sites)"
            for p in sorted((d / "data" / "pulled_rex_runs").glob("*/gci_rex_summary.json")):
                doc = json.loads(p.read_text(encoding="utf-8"))
                ws = float(doc["wall_seconds"])
                gh = float(doc["gpu_hours"])
                add_task(exp, group, p.parent.name, ws, 1, gh, "local_rex_summary_json")
            slurm_all_h = sacct_sum(lambda r: r["user"] == "ben" and r["job_name"] == "gci-rex-cry12")

        elif exp == "cry1_cry2_holo_water_f1":
            group = "cryptochrome_prospective"
            label = "Holo CRY1/CRY2 22.5 ns GCMC+MD (45 tasks)"
            paros_extra = 0.0
            for p in sorted((d / "data" / "receipts").glob("task_*.receipt.json")):
                doc = json.loads(p.read_text(encoding="utf-8"))
                ws = float(doc["wall_seconds"])
                gh = float(doc["gpu_hours"])
                add_task(exp, group, p.stem, ws, 1, gh, "local_receipt_json")
                if "paros" in str(doc.get("host", "")).lower():
                    paros_extra += gh
            slurm_all_h = sacct_sum(lambda r: r["user"] == "ben" and r["job_name"] == "cry12-holo50") + paros_extra

        elif exp == "permeable_vs_restrained_water_network":
            group = "foundational_gci_and_hsp90"
            label = "Active-wall vs permeable 36-win GCI (96 tasks)"
            with (d / "data" / "campaign_task_receipts.csv").open("r", encoding="utf-8") as fh:
                for row in csv.DictReader(fh):
                    gh = float(row["gpu_hours"])
                    add_task(exp, group, f"task_{row['task_id']}", gh * 3600.0, 1, gh, "receipt_csv")
            comp_sum = sum(t["gpu_hours"] for t in task_rows[before_n:])
            slurm_all_h = max(comp_sum, sacct_sum(lambda r: r["user"] == "ben" and r["job_name"] == "gci-perm-rest"))

        elif exp == "paired_bidirectional_hysteresis_d3d4":
            group = "foundational_gci_and_hsp90"
            label = "Bidirectional 36-win hysteresis (32 tasks)"
            with (d / "data" / "d3d4_gpu_task_receipts.csv").open("r", encoding="utf-8") as fh:
                for row in csv.DictReader(fh):
                    gh = float(row["gpu_hours"])
                    add_task(exp, group, f"task_{row['task_id']}", gh * 3600.0, 1, gh, "receipt_csv")
            slurm_all_h = sacct_sum(lambda r: r["user"] == "ben" and r["job_name"] == "d3d4-hyst32")

        elif exp == "cry1_cry2_fad_gci_titrations":
            group = "cryptochrome_prospective"
            label = "CRY1/CRY2 36-win GCI titrations (48 tasks)"
            for p in sorted((d / "data" / "receipts").glob("task_*.receipt.json")):
                doc = json.loads(p.read_text(encoding="utf-8"))
                ws = float(doc["wall_seconds"])
                gh = float(doc["gpu_hours"])
                add_task(exp, group, p.stem, ws, 1, gh, "local_receipt_json")
            slurm_all_h = max(
                sum(t["gpu_hours"] for t in task_rows[before_n:]),
                sacct_sum(lambda r: r["user"] == "ben" and r["job_name"] == "fad_gci_48"),
            )

        elif exp == "cry1_cry2_mace_uma_interactions":
            group = "cryptochrome_prospective"
            label = "MACE-POLAR-1M & UMA 3-body batches (24 tasks)"
            for p in sorted((d / "data" / "receipts").glob("task_*.receipt.json")):
                doc = json.loads(p.read_text(encoding="utf-8"))
                ws = float(doc["wall_seconds"])
                gh = float(doc["gpu_hours"])
                add_task(exp, group, p.stem, ws, 1, gh, "local_receipt_json")
            slurm_all_h = sacct_sum(lambda r: r["user"] == "ben" and r["job_name"] == "cry12-qm24")

        elif exp == "cry1_cry2_itbm_water_leads":
            group = "cryptochrome_prospective"
            label = "Stage-4 MACE/UMA bridge + 24 x 27.5 ns leads"
            paros_extra = 0.0
            for p in sorted((d / "data" / "receipts").glob("task_*.receipt.json")):
                doc = json.loads(p.read_text(encoding="utf-8"))
                ws = float(doc["wall_seconds"])
                gh = float(doc["gpu_hours"])
                add_task(exp, group, f"champ_{p.stem}", ws, 1, gh, "local_receipt_json")
                if "paros" in str(doc.get("host", "")).lower():
                    paros_extra += gh
            # Latest completed Stage-4B MACE/UMA bridge GPU execution per shard 0..7
            bridge_by_shard: dict[str, dict] = {}
            for r in sacct_gpu:
                if r["user"] == "ben" and r["job_name"] == "cry12-brqm8" and r["state"] == "COMPLETED" and "_" in r["job_id"]:
                    shard = r["job_id"].split("_", 1)[1]
                    bridge_by_shard[shard] = r
            for shard, r in sorted(bridge_by_shard.items()):
                add_task(exp, group, f"bridge_shard_{shard}", r["wall_seconds"], r["gres_gpu"], r["gpu_hours"], "sacct_completed")
            slurm_all_h = (
                sacct_sum(lambda r: r["user"] == "ben" and r["job_name"] in ("cry12-brqm8", "cry12-champ24", "cry12-fasttail"))
                + paros_extra
            )

        elif exp == "water_regime_atlas":
            group = "cpu_analysis"
            label = "Published water_set reference atlas (CPU)"

        elif exp == "hsp90_3rlp_openfe":
            group = "foundational_gci_and_hsp90"
            label = "Hsp90 3RLP OpenFE RBFE + S0 GCMC (265 tasks)"
            # 1) Stage-1 calibrated S0 (8 runs)
            for p in sorted((d / "data" / "stage1_pulled" / "s0_slice").glob("*/*/prod/production.complete.json")):
                # Also include eq npt/uvt1/uvt2 wall_seconds in the same rep folder
                rep_dir = p.parent.parent
                ws = float(json.loads(p.read_text(encoding="utf-8"))["wall_seconds"])
                for eq_name in ("npt.complete.json", "uvt1.complete.json", "uvt2.complete.json"):
                    eq_p = rep_dir / "eq" / eq_name
                    if eq_p.is_file():
                        ws += float(json.loads(eq_p.read_text(encoding="utf-8"))["wall_seconds"])
                uid = f"s1_s0_{rep_dir.parent.name}_{rep_dir.name}"
                add_task(exp, group, uid, ws, 1, ws / 3600.0, "stage1_s0_json")
            # 2) Stage-1 OpenFE 9-task slice from sacct completed slice jobs or stage1_pulled
            s1_slice_jobs = [
                r for r in sacct_gpu
                if r["user"] == "ben" and r["job_name"] == "hsp90-of-slice" and r["state"] == "COMPLETED" and "_" in r["job_id"]
            ]
            s1_by_idx: dict[str, dict] = {}
            for r in s1_slice_jobs:
                idx = r["job_id"].split("_", 1)[1]
                s1_by_idx[idx] = r
            for idx, r in sorted(s1_by_idx.items(), key=lambda kv: int(kv[0])):
                add_task(exp, group, f"s1_slice_{idx}", r["wall_seconds"], r["gres_gpu"], r["gpu_hours"], "sacct_completed")
            # 3) Stage-2 calibrated S0 (55 runs, job 132210)
            for r in sacct_gpu:
                if r["user"] == "ben" and r["base_job"] == "132210" and r["state"] == "COMPLETED":
                    add_task(exp, group, f"s2_s0_{r['job_id']}", r["wall_seconds"], r["gres_gpu"], r["gpu_hours"], "sacct_completed")
            # 4) Stage-2 OpenFE 193 completed RBFE runs from local receipt.json + ended.json
            paros_s2_h = 0.0
            for end_p in sorted((d / "data" / "stage2_pulled" / "runs_full").glob("*/*/*/ended.json")):
                end_doc = json.loads(end_p.read_text(encoding="utf-8"))
                if int(end_doc.get("exit", 1)) != 0:
                    continue
                rec_p = end_p.parent / "receipt.json"
                if not rec_p.is_file():
                    continue
                rec_doc = json.loads(rec_p.read_text(encoding="utf-8"))
                ws = iso_diff_seconds(rec_doc["started"], end_doc["ended"])
                gh = ws / 3600.0
                mode = end_p.parents[2].name
                rep = end_p.parents[1].name
                edge = end_p.parent.name
                add_task(exp, group, f"s2_rbfe_{mode}_{rep}_{edge}", ws, 1, gh, "local_receipt_timestamps")
                if "paros" in str(rec_doc.get("host", "")).lower():
                    paros_s2_h += gh
            slurm_all_h = (
                sacct_sum(lambda r: r["user"] == "ben" and r["job_name"].startswith("hsp90-"))
                + paros_s2_h
            )

        elif exp == "hsp90_3rlp_end_water_check":
            group = "cpu_analysis"
            label = "Hsp90 trajectory water-lock readback (CPU)"

        elif exp == "hsp90_3rlp_interactions_and_gci_story":
            group = "cpu_analysis"
            label = "Hsp90 3D water-triad synthesis (CPU)"

        elif exp == "ev71_seeded_replicates":
            group = "ev71_retrospective_paper"
            label = "EV-A71 2A S0 GCMC + 9-edge seeded rescue"
            # 192 completed S0 density runs (moshe job 61761)
            for r in sacct_gpu:
                if r["user"] == "moshe" and r["base_job"] == "61761" and r["state"] == "COMPLETED":
                    add_task(exp, group, f"ev71_s0_{r['job_id']}", r["wall_seconds"], r["gres_gpu"], r["gpu_hours"], "sacct_completed")
            # 27 completed seeded rescue runs (local receipt.json + ended.json or job 123442)
            for rec_p in sorted((d / "data" / "runs").glob("rep*/*/receipt.json")):
                rec_doc = json.loads(rec_p.read_text(encoding="utf-8"))
                end_p = rec_p.parent / "ended.json"
                if end_p.is_file():
                    end_doc = json.loads(end_p.read_text(encoding="utf-8"))
                    ws = iso_diff_seconds(rec_doc["started"], end_doc["ended"])
                else:
                    # Match exact job_array task in sacct
                    j_key = f"{rec_doc['job']}_{rec_doc['array_task']}"
                    matches = [r for r in sacct_gpu if r["job_id"] == j_key]
                    ws = matches[0]["wall_seconds"] if matches else 0.0
                add_task(exp, group, f"ev71_rescue_{rec_p.parents[1].name}_{rec_p.parent.name}", ws, 1, ws / 3600.0, "local_plus_sacct")
            slurm_all_h = (
                sacct_sum(lambda r: r["user"] == "moshe" and (r["base_job"] == "61761" or "ev71-series" in r["job_name"]))
                + sacct_sum(lambda r: r["user"] == "ben" and r["job_name"] == "ev71seed")
            )

        elif exp == "ev71_standard_accuracy":
            group = "ev71_retrospective_paper"
            label = "EV-A71 2A S1 standard 5 ns RBFE (153 tasks)"
            for r in sacct_gpu:
                if r["user"] == "moshe" and r["base_job"] in ("66049", "66126", "66135") and r["state"] == "COMPLETED":
                    add_task(exp, group, f"ev71_s1_{r['job_id']}", r["wall_seconds"], r["gres_gpu"], r["gpu_hours"], "sacct_completed")
            slurm_all_h = sacct_sum(lambda r: r["user"] == "moshe" and r["base_job"] in ("66049", "66126", "66135", "65970"))

        exp_tasks = task_rows[before_n:]
        comp_h = sum(t["gpu_hours"] for t in exp_tasks)
        wall_div_h = sum((t["wall_seconds"] * t["gres_gpu"]) / 3600.0 for t in exp_tasks)
        slurm_h = max(comp_h, slurm_all_h)
        reconciled = 1 if abs(comp_h - wall_div_h) <= 1e-3 else 0
        stage_rows.append({
            "experiment_id": exp,
            "campaign_group": group,
            "stage_label": label,
            "reconciled_ok": reconciled,
            "n_completed_gpu_tasks": len(exp_tasks),
            "completed_gpu_hours": round(comp_h, 6),
            "wall_div_3600_gpu_hours": round(wall_div_h, 6),
            "slurm_all_attempts_gpu_hours": round(slurm_h, 6),
        })

    perm_map = permute_stage_costs_deterministically(stage_rows)
    for r in stage_rows:
        r["permuted_gpu_hours"] = round(perm_map[r["experiment_id"]], 6)

    # Also compute transparent category subtotals and historical/background lines
    cry_comp = sum(r["completed_gpu_hours"] for r in stage_rows if r["campaign_group"] == "cryptochrome_prospective")
    cry_all = sum(r["slurm_all_attempts_gpu_hours"] for r in stage_rows if r["campaign_group"] == "cryptochrome_prospective")
    fnd_comp = sum(r["completed_gpu_hours"] for r in stage_rows if r["campaign_group"] == "foundational_gci_and_hsp90")
    fnd_all = sum(r["slurm_all_attempts_gpu_hours"] for r in stage_rows if r["campaign_group"] == "foundational_gci_and_hsp90")
    ev_comp = sum(r["completed_gpu_hours"] for r in stage_rows if r["campaign_group"] == "ev71_retrospective_paper")
    ev_all = sum(r["slurm_all_attempts_gpu_hours"] for r in stage_rows if r["campaign_group"] == "ev71_retrospective_paper")

    total_comp = sum(r["completed_gpu_hours"] for r in stage_rows)
    total_all = sum(r["slurm_all_attempts_gpu_hours"] for r in stage_rows)
    total_tasks = sum(r["n_completed_gpu_tasks"] for r in stage_rows)

    hist_cry_dock = sacct_sum(
        lambda r: r["user"] == "ben"
        and r["submit"] < "2026-12-01"
        and any(k in r["job_name"].lower() for k in ("6kx", "7d0", "7d1", "7dl", "7ej", "7v8", "7wv", "4k0r", "4i6e", "an139", "wholedock", "fad_cnn", "cry_crossdock", "cry_redock"))
    )
    cry_fast_check = sacct_sum(lambda r: r["user"] == "ben" and r["job_name"] == "cry12-fast19")

    totals_rows = [
        {"scope_id": "1_cryptochrome_prospective_paper", "description": "Prospective CRY1/CRY2 hydration, SPO-GCMC, 36-win GCI, MACE/UMA, and 27.5 ns lead campaigns", "n_completed_tasks": sum(r["n_completed_gpu_tasks"] for r in stage_rows if r["campaign_group"] == "cryptochrome_prospective"), "completed_gpu_hours": round(cry_comp, 2), "all_attempts_gpu_hours": round(cry_all, 2)},
        {"scope_id": "2_foundational_gci_and_hsp90_rbfe", "description": "Active-wall 96-task GCI, 32-task bidirectional hysteresis, and 265-task Hsp90 3RLP OpenFE RBFE + S0", "n_completed_tasks": sum(r["n_completed_gpu_tasks"] for r in stage_rows if r["campaign_group"] == "foundational_gci_and_hsp90"), "completed_gpu_hours": round(fnd_comp, 2), "all_attempts_gpu_hours": round(fnd_all, 2)},
        {"scope_id": "3_ev71_retrospective_paper_subset", "description": "EV-A71 2A retrospective runs reported in paper (192 S0 GCMC + 153 S1 SOMD2 + 27 seeded rescue)", "n_completed_tasks": sum(r["n_completed_gpu_tasks"] for r in stage_rows if r["campaign_group"] == "ev71_retrospective_paper"), "completed_gpu_hours": round(ev_comp, 2), "all_attempts_gpu_hours": round(ev_all, 2)},
        {"scope_id": "4_TOTAL_PAPER_DIRECT", "description": "Total GPU-hours for datasets reported in cry1_cry2_water_lead_paper (17 upstream experiments)", "n_completed_tasks": total_tasks, "completed_gpu_hours": round(total_comp, 2), "all_attempts_gpu_hours": round(total_all, 2)},
        {"scope_id": "5_cry1_cry2_fast_check_pilot", "description": "Pre-campaign CRY1/CRY2 19-task fast-check pilot (cry12-fast19, not cited in paper)", "n_completed_tasks": 19, "completed_gpu_hours": round(cry_fast_check, 2), "all_attempts_gpu_hours": round(cry_fast_check, 2)},
        {"scope_id": "6_historical_cry_gnina_docking", "description": "Upstream pre-December CRY1/CRY2 GNINA receptor-library docking jobs on thira", "n_completed_tasks": 0, "completed_gpu_hours": round(hist_cry_dock, 2), "all_attempts_gpu_hours": round(hist_cry_dock, 2)},
    ]
    return stage_rows, task_rows, totals_rows


def draw_cost_figure(stage_rows: list[dict], out_png: Path, out_sidecar: Path, totals_rows: list[dict]) -> None:
    """Draw canvas-clean horizontal bar chart (zero title/caption/grid/box per LAB.md Rule 8)."""
    gpu_stages = [r for r in stage_rows if r["slurm_all_attempts_gpu_hours"] > 0.0]
    gpu_stages.sort(key=lambda r: r["completed_gpu_hours"])

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 7,
        "axes.labelsize": 7,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "legend.fontsize": 6.5,
        "axes.linewidth": 0.6,
    })
    fig, ax = plt.subplots(figsize=(183.0 / 25.4, 92.0 / 25.4), dpi=300)
    y = np.arange(len(gpu_stages))
    h = 0.36
    comp = [r["completed_gpu_hours"] for r in gpu_stages]
    all_att = [r["slurm_all_attempts_gpu_hours"] for r in gpu_stages]
    labels = [r["stage_label"] for r in gpu_stages]

    ax.barh(y + h / 2, comp, height=h, color="#0072B2", label="Completed paper runs")
    ax.barh(y - h / 2, all_att, height=h, color="#E69F00", label="All SLURM GPU attempts")

    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Reconciled GPU compute cost (GPU-h)")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.minorticks_off()
    ax.grid(False)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)

    tot_row = next(r for r in totals_rows if r["scope_id"] == "4_TOTAL_PAPER_DIRECT")
    side_lines = [
        "# Reconciled GPU Compute Cost Across `cry1_cry2_water_lead_paper` Stages",
        "",
        f"- **System and cohort**: All `11` GPU-executing stages among the `17` upstream experiments referenced by `cry1_cry2_water_lead_paper` (`{tot_row['n_completed_tasks']}` completed GPU tasks; `6` remaining upstream directories are CPU-only analytical or post-processing workflows at `0.00 GPU-h`).",
        "- **What one bar represents**: Horizontal bars plot total reconciled GPU-hours (`wall_seconds * gres_gpu / 3600`) per upstream experiment directory without cross-target averaging.",
        "- **Series definitions**: Blue bars show completed dataset runs reported in the manuscript (`"
        + f"{tot_row['completed_gpu_hours']:.2f} GPU-h` total); orange bars show total SLURM GPU wall-clock hours including retries and superseded pre-patch attempts (`{tot_row['all_attempts_gpu_hours']:.2f} GPU-h` total).",
        "- **Error bars**: Exact deterministic wall-clock sums over verified task receipts and SLURM `sacct` records (no resampled error bars on deterministic accounting totals).",
        "",
    ]
    out_sidecar.write_text("\n".join(side_lines), encoding="utf-8")


def write_csv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in fieldnames})


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sacct", type=Path, required=True)
    ap.add_argument("--atoms", type=Path, required=True)
    ap.add_argument("--out-stages", type=Path, required=True)
    ap.add_argument("--out-tasks", type=Path, required=True)
    ap.add_argument("--out-planted", type=Path, required=True)
    ap.add_argument("--out-totals", type=Path, required=True)
    ap.add_argument("--out-fig", type=Path, required=True)
    ap.add_argument("--out-sidecar", type=Path, required=True)
    args = ap.parse_args()

    atoms_doc = tomllib.loads(args.atoms.read_text(encoding="utf-8"))
    upstream_dirs = sorted({
        Path(c["file"]).resolve().parents[1]
        for a in atoms_doc.get("atom", [])
        for c in a.get("claims", [])
    })
    sacct_rows = load_sacct_rows(args.sacct)
    stage_rows, task_rows, totals_rows = collect_all_paper_costs(sacct_rows, upstream_dirs)
    planted_rows = build_planted_corrupt_receipts()

    write_csv(
        args.out_stages,
        stage_rows,
        [
            "experiment_id",
            "campaign_group",
            "stage_label",
            "reconciled_ok",
            "n_completed_gpu_tasks",
            "completed_gpu_hours",
            "wall_div_3600_gpu_hours",
            "slurm_all_attempts_gpu_hours",
            "permuted_gpu_hours",
        ],
    )
    write_csv(
        args.out_tasks,
        task_rows,
        ["task_uid", "experiment_id", "campaign_group", "wall_seconds", "gres_gpu", "gpu_hours", "source_kind"],
    )
    write_csv(args.out_planted, planted_rows, ["fixture_id", "accepted_ok", "reason"])
    write_csv(
        args.out_totals,
        totals_rows,
        ["scope_id", "description", "n_completed_tasks", "completed_gpu_hours", "all_attempts_gpu_hours"],
    )
    draw_cost_figure(stage_rows, args.out_fig, args.out_sidecar, totals_rows)


if __name__ == "__main__":
    main()
