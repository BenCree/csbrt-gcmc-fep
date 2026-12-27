#!/usr/bin/env python3
"""End-to-end verification tests for cry1_cry2_prospective_panel_27p5ns_md (F1)."""

from __future__ import annotations

import csv
import importlib.util
import json
import math
import statistics
import sys
from pathlib import Path

EXP_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = EXP_ROOT / "data"

MANIFEST_FILES = [
    "pareto_cry1_12.csv",
    "pareto_cry2_12.csv",
    "probes_cry1_12.csv",
    "probes_cry2_12.csv",
]
CONTROL_FILES = [
    "planted_bad_8.csv",
    "clean_fixtures_8.csv",
    "rmsd_offset_ka_8.csv",
]
ALLOWED_PDB_STRUCTURES = {"cry1_7dli", "cry2_7ej9", "cry2_7v8z"}


def _load_rows(filename: str) -> list[dict[str, str]]:
    with (DATA_DIR / filename).open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert rows, f"{filename} is empty"
    for idx, row in enumerate(rows):
        for col, val in row.items():
            assert val is not None and val.strip() != "", f"{filename}[{idx}].{col} is empty"
            assert val.strip().lower() != "nan", f"{filename}[{idx}].{col} is NaN"
    return rows


def _load_validator():
    spec = importlib.util.spec_from_file_location(
        "stage_controls", EXP_ROOT / "scripts" / "stage_controls.py"
    )
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    sys.modules["stage_controls"] = mod
    spec.loader.exec_module(mod)
    return mod.validate_staging_record


def test_panel_counts_pdb_only_seeds_and_gpu_budget() -> None:
    all_rows: list[dict[str, str]] = []
    for fn in MANIFEST_FILES:
        rows = _load_rows(fn)
        assert len(rows) == 12, f"{fn} expected 12 rows, got {len(rows)}"
        all_rows.extend(rows)

    assert len(all_rows) == 48
    assert len({int(r["task_id"]) for r in all_rows}) == 48
    assert len({int(r["rng_seed"]) for r in all_rows}) == 48

    cry1_complexes = {r["complex_id"] for r in all_rows if r["isoform"] == "CRY1"}
    cry2_complexes = {r["complex_id"] for r in all_rows if r["isoform"] == "CRY2"}
    assert len(cry1_complexes) == 8
    assert len(cry2_complexes) == 8
    assert "CRY1_KL001" in cry1_complexes
    assert "CRY2_SHP656" in cry2_complexes

    for r in all_rows:
        assert r["structure_id"] in ALLOWED_PDB_STRUCTURES
        assert int(r["pdb_only_ok"]) == 1
        assert int(r["seed_unique_ok"]) == 1
        assert int(r["packing_guard_ok"]) == 1
        assert int(r["staged_ready_ok"]) == 1
        assert float(r["backbone_k_kj_mol_nm2"]) == 0.0
        assert float(r["gamma_wat"]) == 1.0
        if int(r["is_crystal_control"]) == 0:
            assert float(r["packing_fraction"]) <= 0.85
            assert int(r["packing_le_0p85_ok"]) == 1
        elif r["compound_id"] == "SHP656":
            assert math.isclose(float(r["packing_fraction"]), 0.9593, abs_tol=1e-4)
            assert int(r["packing_le_0p85_ok"]) == 0
        elif r["compound_id"] == "KL001":
            assert math.isclose(float(r["packing_fraction"]), 0.7953, abs_tol=1e-4)
            assert int(r["packing_le_0p85_ok"]) == 1

    # Guard-8 exact GPU-hour reconciliation
    g5 = sum(float(r["gpu_hours_5ns_gate"]) for r in all_rows)
    g27p = sum(float(r["gpu_hours_27p5ns_packed"]) for r in all_rows)
    g27u = sum(float(r["gpu_hours_27p5ns_unpacked"]) for r in all_rows)
    assert math.isclose(g5, 20.16, abs_tol=1e-6)
    assert math.isclose(g27p, 117.60, abs_tol=1e-6)
    assert math.isclose(g27u, 162.24, abs_tol=1e-6)


def test_controls_and_rmsd_known_answer() -> None:
    for fn in CONTROL_FILES:
        assert len(_load_rows(fn)) == 8

    validate = _load_validator()
    clean_rows = _load_rows("clean_fixtures_8.csv")
    bad_rows = _load_rows("planted_bad_8.csv")

    seen_seeds: set[int] = set()
    for r in clean_rows:
        reasons = validate(r, seen_seeds)
        assert not reasons, f"Clean fixture {r['fixture_id']} unexpectedly refused: {reasons}"
        assert int(r["accepted_ok"]) == 1
        seen_seeds.add(int(r["rng_seed"]))

    for r in bad_rows:
        reasons = validate(r, seen_seeds)
        assert reasons, f"Bad fixture {r['fixture_id']} unexpectedly accepted"
        assert int(r["validator_refused_ok"]) == 1
        assert int(r["falsely_accepted"]) == 0

    ka_rows = _load_rows("rmsd_offset_ka_8.csv")
    measured = [float(r["measured_rmsd_A"]) for r in ka_rows]
    assert math.isclose(statistics.mean(measured), 2.50, abs_tol=1e-6)
    assert statistics.stdev(measured) > 0.1
    for r in ka_rows:
        assert float(r["abs_err_A"]) < 1e-6
        assert float(r["superposed_rmsd_A"]) < 1e-6
        assert int(r["recovery_ok"]) == 1


def test_wave1_subagent_log_and_claim_verdicts() -> None:
    log_path = EXP_ROOT / "research" / "subagents.jsonl"
    records = [json.loads(line) for line in log_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    assert len(records) == 5
    assert {r["wave"] for r in records} == {1}
    assert {r["effort_tier"] for r in records} == {"complex"}
    assert {r["status"] for r in records} == {"completed"}

    seen_paths: set[str] = set()
    for rec in records:
        owned = set(rec["task_boundaries"]["owned_paths"])
        assert not (owned & seen_paths), f"Overlapping owned_paths for {rec['id']}"
        seen_paths |= owned
        assert 6 <= int(rec["tool_calls"]) <= 12
        assert rec["read_only"] is False
        for art in rec["artifact_paths"]:
            ap = EXP_ROOT / art
            assert ap.is_file() and ap.stat().st_size > 0

    claims = json.loads((EXP_ROOT / "results" / "claims.json").read_text(encoding="utf-8"))
    assert claims.get("n_spec_errors", 0) == 0
    for row in claims["relationships"]:
        assert row["verdict"] == "agrees", f"{row['id']} verdict was {row['verdict']}: {row.get('why')}"
