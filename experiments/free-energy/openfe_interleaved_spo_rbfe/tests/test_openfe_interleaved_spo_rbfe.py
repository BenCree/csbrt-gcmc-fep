"""Verification tests for openfe_interleaved_spo_rbfe (F3)."""

from __future__ import annotations

import csv
import importlib.util
import json
import math
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _load_csv(rel: str) -> list[dict[str, str]]:
    path = ROOT / rel
    assert path.is_file() and path.stat().st_size > 0, f"missing or empty: {rel}"
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert rows, f"no rows in {rel}"
    for i, row in enumerate(rows):
        for col, val in row.items():
            assert val is not None and val.strip() != "", f"{rel}:{i}:{col} is empty"
            assert val.strip().lower() not in {"nan", "inf", "-inf", "none", "null", "na"}, (
                f"{rel}:{i}:{col} is invalid: {val!r}"
            )
    return rows


def _load_stage_controls():
    spec = importlib.util.spec_from_file_location("stage_controls", ROOT / "scripts" / "stage_controls.py")
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_row_counts_and_no_fabricated_ddg() -> None:
    hook = _load_csv("data/hook_contract_12.csv")
    hsp90 = _load_csv("data/hsp90_39_tasks.csv")
    cry1 = _load_csv("data/cry1_24_tasks.csv")
    cry2 = _load_csv("data/cry2_24_tasks.csv")
    bad = _load_csv("data/planted_hrex_bad_8.csv")
    clean = _load_csv("data/clean_hrex_fixtures_8.csv")
    closure = _load_csv("data/cycle_closure_ka_8.csv")
    offset = _load_csv("data/frame_offset_ka_8.csv")

    assert len(hook) == 12
    assert len(hsp90) == 39
    assert len(cry1) == 24
    assert len(cry2) == 24
    assert len(bad) == 8
    assert len(clean) == 8
    assert len(closure) == 8
    assert len(offset) == 8

    # Ensure no fabricated RBFE prediction columns appear in staging tables.
    for rows in (hsp90, cry1, cry2):
        cols = set(rows[0].keys())
        forbidden = {c for c in cols if "pred_ddg" in c or "f3_ddg" in c or "mbar_ddg" in c}
        assert not forbidden, f"unexpected fabricated ddG columns: {forbidden}"


def test_hsp90_edges_w903_and_ring_breaking() -> None:
    rows = _load_csv("data/hsp90_39_tasks.csv")
    edges = {r["edge_id"] for r in rows}
    assert len(edges) == 13
    rb = [r for r in rows if int(r["ring_breaking_edge"]) == 1]
    assert len(rb) == 6
    assert {r["edge_id"] for r in rb} == {"hsp90_cmpd_9__to__cmpd_7", "hsp90_cmpd_9__to__cmpd_8"}
    assert all(int(r["initial_lambda_windows"]) == 22 for r in rb)
    non_rb = [r for r in rows if int(r["ring_breaking_edge"]) == 0]
    assert all(int(r["initial_lambda_windows"]) == 11 for r in non_rb)
    w903 = [r for r in rows if int(r["track_w903_site"]) == 1]
    assert len(w903) == 3
    assert {r["edge_id"] for r in w903} == {"hsp90_cmpd_13__to__cmpd_17"}
    assert all(int(r["chg_diff"]) == 0 and int(r["zero_charge_ok"]) == 1 for r in rows)


def test_cry_star_maps_pdb_only_neutral_and_shared_leads() -> None:
    cry1 = _load_csv("data/cry1_24_tasks.csv")
    cry2 = _load_csv("data/cry2_24_tasks.csv")

    assert len({r["edge_id"] for r in cry1}) == 8
    assert len({r["edge_id"] for r in cry2}) == 8
    assert {r["hub_ligand"] for r in cry1} == {"KL001"}
    assert {r["hub_ligand"] for r in cry2} == {"SHP656"}
    assert {r["ligand_b_structure_id"] for r in cry1} == {"cry1_7dli"}
    assert {r["ligand_b_structure_id"] for r in cry2} == {"cry2_7v8z", "cry2_7ej9"}
    assert all(int(r["chg_diff"]) == 0 and int(r["pdb_only_ok"]) == 1 for r in cry1 + cry2)

    shared1 = {r["ligand_b"] for r in cry1 if int(r["shared_dual_isoform"]) == 1}
    shared2 = {r["ligand_b"] for r in cry2 if int(r["shared_dual_isoform"]) == 1}
    assert shared1 == shared2 == {"ITBM_12395", "ITBM_04960", "ITBM_12844"}


def test_global_seed_uniqueness_and_guard8_totals() -> None:
    hsp90 = _load_csv("data/hsp90_39_tasks.csv")
    cry1 = _load_csv("data/cry1_24_tasks.csv")
    cry2 = _load_csv("data/cry2_24_tasks.csv")

    seeds: list[int] = []
    for rows in (hsp90, cry1, cry2):
        for r in rows:
            seeds.extend([int(r["run_seed"]), int(r["gcmc_seed"])])
            g = float(r["gres_gpu"])
            assert math.isclose(float(r["wall_seconds_2p5ns"]) * g / 3600.0, float(r["gpu_hours_2p5ns"]), abs_tol=1e-9)
            assert math.isclose(float(r["wall_seconds_5ns"]) * g / 3600.0, float(r["gpu_hours_5ns"]), abs_tol=1e-9)
    assert len(seeds) == 174 and len(set(seeds)) == 174

    assert math.isclose(sum(float(r["gpu_hours_2p5ns"]) for r in hsp90), 156.0, abs_tol=1e-9)
    assert math.isclose(sum(float(r["gpu_hours_5ns"]) for r in hsp90), 312.0, abs_tol=1e-9)
    assert math.isclose(sum(float(r["gpu_hours_2p5ns"]) for r in cry1), 96.0, abs_tol=1e-9)
    assert math.isclose(sum(float(r["gpu_hours_2p5ns"]) for r in cry2), 96.0, abs_tol=1e-9)
    assert math.isclose(sum(float(r["gpu_hours_5ns"]) for r in cry1 + cry2), 384.0, abs_tol=1e-9)


def test_controls_and_known_answers() -> None:
    bad = _load_csv("data/planted_hrex_bad_8.csv")
    clean = _load_csv("data/clean_hrex_fixtures_8.csv")
    closure = _load_csv("data/cycle_closure_ka_8.csv")
    offset = _load_csv("data/frame_offset_ka_8.csv")

    assert all(int(r["falsely_accepted"]) == 0 for r in bad)
    assert all(int(r["accepted_ok"]) == 1 for r in clean)
    assert all(abs(float(r["cycle_closure_kcal"])) <= 5e-4 for r in closure)
    assert len({float(r["cycle_closure_kcal"]) for r in closure}) > 1
    assert all(abs(float(r["recovered_offset_a"]) - 2.50) <= 2e-3 for r in offset)
    assert len({float(r["recovered_offset_a"]) for r in offset}) > 1

    mod = _load_stage_controls()
    ok, reason = mod.validate_spo_hrex_spec(
        {
            "active_gcmc_masked": False,
            "free_leg_padding_nm": 1.5,
            "complex_leg_padding_nm": 1.0,
            "chg_diff": 0,
            "seed_unique": True,
            "run_seed": 11,
            "gcmc_seed": 22,
            "bp4_swap_rate": 0.35,
            "structure_id": "3RLP",
            "gres_gpu": 1,
            "wall_seconds": 14400.0,
            "gpu_hours": 4.0,
            "ring_breaking_edge": 0,
            "n_lambda_windows": 11,
        }
    )
    assert not ok and "unmasked" in reason


def test_claimcheck_artifacts_and_subagent_disjointness() -> None:
    ctx = tomllib.loads((ROOT / "context.toml").read_text(encoding="utf-8"))
    pending = tomllib.loads((ROOT / "context.pending.toml").read_text(encoding="utf-8"))
    assert ctx["research"]["effort_scaling"]["complex"]["wave_size"] == 5
    assert all(r.get("family") == "spo_hrex_f3" for r in pending["relationships"])

    belief_claims = ctx["belief"]["claims"]
    assert any(
        c["subject"] == "interleaved_spo_hrex"
        and c["predicate"] == "supersedes"
        and c["object"] == "static_s0_seeded_hrex"
        for c in belief_claims
    )
    untested_subjects = {c["subject"] for c in belief_claims if c.get("status") == "untested"}
    assert {"hsp90_w903_clash_resolved", "cry1_cry2_isoform_ddg_ranked"} <= untested_subjects

    sa_lines = [json.loads(line) for line in (ROOT / "research" / "subagents.jsonl").read_text().splitlines() if line.strip()]
    assert len(sa_lines) == 5
    seen_owned: set[str] = set()
    for rec in sa_lines:
        owned = set(rec["task_boundaries"]["owned_paths"])
        excluded = set(rec["task_boundaries"]["excluded_paths"])
        assert owned.isdisjoint(excluded)
        assert owned.isdisjoint(seen_owned)
        seen_owned |= owned
        assert rec["wave"] == 1
        assert rec["effort_tier"] == "complex"
        assert rec["status"] == "completed"
        assert 6 <= rec["tool_calls"] <= 12
        for art in rec["artifact_paths"]:
            p = ROOT / art
            assert p.is_file() and p.stat().st_size > 0

    for rel in ("results/claims.json", "results/belief.json", "results/croissant.json", "results/graph.ttl", "results/dcat.ttl"):
        p = ROOT / rel
        assert p.is_file() and p.stat().st_size > 0
    claims_doc = json.loads((ROOT / "results" / "claims.json").read_text(encoding="utf-8"))
    assert claims_doc.get("n_spec_errors", 0) == 0
