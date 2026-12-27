"""Verification tests for Experiment F4 (`gci_flexible_pocket_and_480cyc_closure`)."""
from __future__ import annotations

import csv
import json
import math
import statistics
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

APPROVED_CRY_PDBS = frozenset({
    "6KX4", "7D0M", "6KX5", "6KX6", "6KX7", "6LUE", "7D19", "7D1C", "7DLI", "7WVA",
    "4I6E", "7D0N", "4I6G", "4MLP", "6KX8", "7EJ9", "7V8Y", "7V8Z",
})
ALLOWED_ALL_IDS = APPROVED_CRY_PDBS | frozenset({"EV71_X7339A"})
ALL_CSVS = (
    "cry1_flex_16.csv",
    "cry2_flex_16.csv",
    "hyst_480cyc_32.csv",
    "planted_gci_bad_8.csv",
    "clean_gci_fixtures_8.csv",
    "wall_offset_ka_8.csv",
)


def _read_csv(name: str) -> list[dict[str, str]]:
    with (DATA / name).open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def test_zero_empty_or_nan_cells() -> None:
    for name in ALL_CSVS:
        rows = _read_csv(name)
        assert rows, f"{name} is empty"
        for idx, row in enumerate(rows):
            for col, val in row.items():
                assert val is not None and val.strip() != "", f"{name}[{idx}].{col} is empty"
                assert val.strip().lower() not in ("nan", "inf", "-inf", "none_missing"), (
                    f"{name}[{idx}].{col}={val!r}"
                )


def test_row_counts_and_target_composition() -> None:
    c1 = _read_csv("cry1_flex_16.csv")
    c2 = _read_csv("cry2_flex_16.csv")
    h4 = _read_csv("hyst_480cyc_32.csv")
    assert len(c1) == 16
    assert len(c2) == 16
    assert len(h4) == 32
    assert sum(1 for r in c1 if r["sidechain_mode"] == "rigid_pocket") == 8
    assert sum(1 for r in c1 if r["sidechain_mode"] == "trp399_free") == 8
    assert sum(1 for r in c2 if r["sidechain_mode"] == "rigid_pocket") == 8
    assert sum(1 for r in c2 if r["sidechain_mode"] == "trp417_free") == 8
    assert sum(1 for r in h4 if r["target_group"] == "EV71_HS001") == 16
    assert sum(1 for r in h4 if r["target_group"] == "CRY1_7DLI") == 8
    assert sum(1 for r in h4 if r["target_group"] == "CRY2_7V8Z") == 8
    assert sum(1 for r in h4 if r["init_state"] == "wet_start") == 16
    assert sum(1 for r in h4 if r["init_state"] == "dry_start") == 16
    assert len(_read_csv("planted_gci_bad_8.csv")) == 8
    assert len(_read_csv("clean_gci_fixtures_8.csv")) == 8
    assert len(_read_csv("wall_offset_ka_8.csv")) == 8


def test_pdb_allowlist_seeds_44win_and_guard8() -> None:
    all_tasks = (
        _read_csv("cry1_flex_16.csv")
        + _read_csv("cry2_flex_16.csv")
        + _read_csv("hyst_480cyc_32.csv")
    )
    assert len(all_tasks) == 64
    seeds = [int(r["seed"]) for r in all_tasks]
    assert len(set(seeds)) == 64, "Duplicate RNG seed across F4 staged tasks"

    for r in all_tasks:
        assert r["pdb_id"] in ALLOWED_ALL_IDS
        assert "an139" not in r["structure_id"].lower()
        assert "tboc" not in r["structure_id"].lower()
        assert int(r["num_windows"]) == 44
        assert float(r["max_db_dense"]) <= 0.875 + 1e-9
        assert float(r["measured_solute_clearance_A"]) >= 2.0
        assert int(r["staging_verified_ok"]) == 1
        gpuh = float(r["gpu_hours"])
        calc = float(r["wall_seconds"]) * int(r["gres_gpu"]) / (3600.0 * int(r["k_packed"]))
        assert abs(gpuh - calc) < 1e-6, f"Guard-8 mismatch on {r['task_uid']}"

    arm4b_gpuh = sum(float(r["gpu_hours"]) for r in _read_csv("cry1_flex_16.csv") + _read_csv("cry2_flex_16.csv"))
    arm4a_gpuh = sum(float(r["gpu_hours"]) for r in _read_csv("hyst_480cyc_32.csv"))
    assert math.isclose(arm4b_gpuh, 68.80, abs_tol=1e-6)
    assert math.isclose(arm4a_gpuh, 160.00, abs_tol=1e-6)


def test_controls_and_offset_recovery() -> None:
    bad = _read_csv("planted_gci_bad_8.csv")
    clean = _read_csv("clean_gci_fixtures_8.csv")
    off = _read_csv("wall_offset_ka_8.csv")
    assert all(int(r["falsely_accepted"]) == 0 for r in bad)
    assert all(r["failure_reason"] != "none" for r in bad)
    assert all(int(r["accepted_ok"]) == 1 for r in clean)
    assert all(r["failure_reason"] == "none" for r in clean)

    mags = [float(r["recovered_offset_A"]) for r in off]
    assert math.isclose(statistics.mean(mags), 2.50, abs_tol=1e-6)
    assert statistics.stdev(mags) > 0.1
    assert all(float(r["abs_error_A"]) < 1e-6 for r in off)

    nulls = [float(r["gaussian_null_kcal_mol"]) for r in _read_csv("hyst_480cyc_32.csv")]
    assert -0.75 <= statistics.mean(nulls) <= 0.75


def test_pending_toml_and_subagent_log() -> None:
    pending = tomllib.loads((ROOT / "context.pending.toml").read_text(encoding="utf-8"))
    assert pending["meta"]["family"] == "gci_f4"
    rels = pending["relationships"]
    assert any(r["family"] == "gci_f4" and r["claimed_range"] == [-0.5, 0.5] for r in rels)
    assert any(r["family"] == "gci_f4" and r["claimed_range"] == [0.0, 0.10] for r in rels)
    assert sum(1 for r in rels if r["method"] == "sign_flip_mean") >= 3

    lines = [ln for ln in (ROOT / "research" / "subagents.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(lines) == 4
    records = [json.loads(ln) for ln in lines]
    assert {r["id"] for r in records} == {"sa_cry1_flex_gci", "sa_cry2_flex_gci", "sa_480cyc_hyst", "sa_controls"}
    for rec in records:
        assert rec["wave"] == 1
        assert rec["effort_tier"] == "comparison"
        assert rec["status"] == "completed"
        assert rec["read_only"] is False
        assert 6 <= rec["tool_calls"] <= 10
        assert rec["task_boundaries"]["max_tool_calls"] == 14
        for ap in rec["artifact_paths"]:
            p = ROOT / ap
            assert p.is_file() and p.stat().st_size > 0
