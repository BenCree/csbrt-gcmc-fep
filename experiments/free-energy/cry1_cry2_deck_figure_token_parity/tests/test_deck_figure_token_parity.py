"""Verification tests for cry1_cry2_deck_figure_token_parity."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

from check_fig_tokens import audit_figure_snippet  # noqa: E402


def _read_csv(rel: str) -> list[dict[str, str]]:
    with (ROOT / rel).open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_csv_coverage_and_no_empty_or_nan_cells() -> None:
    expected = {
        "data/audit_s02_s11.csv": 10,
        "data/audit_s12_s22.csv": 11,
        "data/audit_all_21.csv": 21,
        "data/planted_fig_drift_8.csv": 8,
        "data/clean_fig_fixtures_8.csv": 8,
    }
    for rel, n_rows in expected.items():
        rows = _read_csv(rel)
        assert len(rows) == n_rows, f"{rel}: expected {n_rows} rows, got {len(rows)}"
        for row in rows:
            for col, val in row.items():
                assert val is not None and val.strip() != "", f"{rel}: empty cell in {col}"
                assert val.strip().lower() != "nan", f"{rel}: NaN cell in {col}"


def test_known_real_defects_detected_with_exact_lines() -> None:
    by_id = {r["slide_id"]: r for r in _read_csv("data/audit_all_21.csv")}
    assert sorted(by_id) == [f"s{i:02d}" for i in range(2, 23)]
    assert all(r["has_resolved_tokens"] == "1" for r in by_id.values())

    assert by_id["s04"]["parity_ok"] == "0"
    assert "L1079" in by_id["s04"]["defect_lines"] and "L1081" in by_id["s04"]["defect_lines"]

    assert by_id["s05"]["parity_ok"] == "0"
    assert "BRD4 intact" in by_id["s05"]["literal_snippets"]
    assert "L1158" in by_id["s05"]["defect_lines"]

    assert by_id["s06"]["parity_ok"] == "0"
    assert "L1302" in by_id["s06"]["defect_lines"]
    assert "[0.45, 0.80]" in by_id["s06"]["literal_snippets"]

    assert by_id["s08"]["parity_ok"] == "0"
    assert "monotonic_claim" in by_id["s08"]["defect_codes"]
    assert "zero_leak_claim" in by_id["s08"]["defect_codes"]
    for ln in ("L1553", "L1554", "L1587", "L1588"):
        assert ln in by_id["s08"]["defect_lines"]

    assert "cross-slide s10/draw_s09:L1694" in by_id["s09"]["info_notes"]
    assert by_id["s10"]["parity_ok"] == "0"
    assert "L1692" in by_id["s10"]["defect_lines"]
    assert "L1694" in by_id["s10"]["defect_lines"]

    assert by_id["s18"]["parity_ok"] == "0"
    assert "occupancy_mean_mismatch" in by_id["s18"]["defect_codes"]

    assert by_id["s20"]["parity_ok"] == "0"
    assert "L2509" in by_id["s20"]["defect_lines"]
    assert "L2557" in by_id["s20"]["defect_lines"]

    assert by_id["s22"]["parity_ok"] == "0"
    assert "isoform_row_mismatch" in by_id["s22"]["defect_codes"]
    assert "missing_panel_d_card" in by_id["s22"]["defect_codes"]
    assert "non_neutral_prose" in by_id["s22"]["defect_codes"]
    assert "L2728" in by_id["s22"]["defect_lines"]


def test_detector_generalizes_to_unseen_snippet() -> None:
    findings_bad, _ = audit_figure_snippet(
        'ax.bar([0, 1], [0.12, 0.88])\n',
        token_values={"X": "0.50"},
    )
    assert any(f.code == "hardcoded_bar_heights" for f in findings_bad)

    findings_clean, _ = audit_figure_snippet(
        'ax.bar([0, 1], heights)\n',
        token_values={"X": "0.50"},
    )
    assert findings_clean == []


def test_fixtures_and_claimcheck_outputs() -> None:
    bad = _read_csv("data/planted_fig_drift_8.csv")
    clean = _read_csv("data/clean_fig_fixtures_8.csv")
    assert all(r["falsely_accepted"] == "0" for r in bad)
    assert all(r["accepted_ok"] == "1" for r in clean)

    claims = json.loads((ROOT / "results/claims.json").read_text(encoding="utf-8"))
    verdicts = {r["id"]: r["verdict"] for r in claims["relationships"]}
    assert verdicts["DECK_TOKENS_PRESENT_OK"] == "agrees"
    assert verdicts["DECK_FIGURES_PARITY_PASS"] == "refuted"
    assert verdicts["PLANTED_BAD_REFUSED_CONTROL"] == "agrees"
    assert verdicts["CLEAN_FIXTURES_PASS_KNOWN_ANSWER"] == "agrees"
    assert verdicts["RANDOM_GAUSSIAN_NULL_CONTROL"] == "agrees"
    assert claims["n_spec_errors"] == 0
    assert claims.get("warnings", []) == []

    belief = json.loads((ROOT / "results/belief.json").read_text(encoding="utf-8"))
    statuses = {
        (c["subject"], c["predicate"], c["object"]): c["status"]
        for c in belief.get("claims", [])
    }
    assert statuses[("figure_script_parity", "is_validated_against", "token_ledger")] == "falsified"
    assert statuses[("deck_v2_rebuilt_from_tokens", "is_validated_against", "token_ledger")] == "untested"

    proposals = json.loads((ROOT / "results/proposals.json").read_text(encoding="utf-8"))
    qids = {q["id"] for q in proposals.get("questions", [])}
    assert "Q_REFUTED_DECK_FIGURES_PARITY_PASS" in qids
    assert all(q.get("answer") for q in proposals.get("questions", []))


def test_disjoint_subagent_log() -> None:
    lines = [
        json.loads(ln)
        for ln in (ROOT / "research/subagents.jsonl").read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    assert {r["id"] for r in lines} == {"sa_audit_s02_s11", "sa_audit_s12_s22", "sa_fig_tokens"}
    assert all(r["wave"] == 1 and r["status"] == "completed" and not r["read_only"] for r in lines)
    seen_owned: set[str] = set()
    for r in lines:
        for p in r["task_boundaries"]["owned_paths"]:
            assert p not in seen_owned
            seen_owned.add(p)
        for art in r["artifact_paths"]:
            ap = ROOT / art
            assert ap.is_file() and ap.stat().st_size > 0
