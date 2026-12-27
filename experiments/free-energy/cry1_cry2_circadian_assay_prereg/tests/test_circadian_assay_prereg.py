"""Tests for F6a: cry1_cry2_circadian_assay_prereg."""
from __future__ import annotations

import csv
import json
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from stage_assay_panel import (  # noqa: E402
    DEFAULT_ZIP_REL,
    load_structure_registries,
    measure_coordinate_displacement_A,
    validate_assay_row,
)


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def test_panel_composition_and_no_empty_cells() -> None:
    rows = _read_csv(ROOT / "data" / "assay_panel_16.csv")
    assert len(rows) == 16
    assert sum(1 for r in rows if r["isoform"] == "CRY1") == 8
    assert sum(1 for r in rows if r["isoform"] == "CRY2") == 8
    assert len({(r["compound_id"], r["isoform"]) for r in rows}) == 16
    assert len({r["compound_id"] for r in rows}) == 16
    assert len({r["blind_id"] for r in rows}) == 16
    assert all(r["blind_id"].startswith("BLD_") for r in rows)
    assert all(r["slot_complete_ok"] == "1" for r in rows)
    assert all(r["rcsb_pdb_verified_ok"] == "1" for r in rows)
    assert all(r["not_quarantined_ok"] == "1" for r in rows)
    assert all(r["expected_readout_status"] == "preregistered_pending_wetlab" for r in rows)
    required = {
        "ITBM_13188",
        "ITBM_12395",
        "ITBM_04960",
        "ITBM_05169",
        "ITBM_07761",
        "ITBM_31109",
        "ITBM_12687",
        "ITBM_06939",
        "ITBM_33046",
        "ITBM_12774",
        "ITBM_09932",
        "ITBM_14823",
        "KL001",
        "SHP656",
    }
    assert required.issubset({r["compound_id"] for r in rows})
    for fname in ("assay_panel_16.csv", "planted_bad_8.csv", "clean_fixtures_8.csv", "random_null_24.csv"):
        for r in _read_csv(ROOT / "data" / fname):
            for k, v in r.items():
                assert v is not None and v.strip() != "" and v.strip().lower() != "nan", f"empty/NaN in {fname}:{k}"


def test_controls_and_distance_ruler() -> None:
    bad_rows = _read_csv(ROOT / "data" / "planted_bad_8.csv")
    clean_rows = _read_csv(ROOT / "data" / "clean_fixtures_8.csv")
    null_rows = _read_csv(ROOT / "data" / "random_null_24.csv")
    assert len(bad_rows) == 8
    assert all(r["falsely_accepted"] == "0" for r in bad_rows)
    assert all(r["fault_caught_ok"] == "1" for r in bad_rows)
    assert len(clean_rows) == 8
    assert all(r["accepted_ok"] == "1" for r in clean_rows)
    offsets = [float(r["recovered_offset_A"]) for r in clean_rows]
    planted = [float(r["planted_offset_A"]) for r in clean_rows]
    assert len(set(offsets)) == 8
    assert abs(sum(offsets) / len(offsets) - 2.5) < 1e-9
    for p, rec in zip(planted, offsets):
        assert abs(p - rec) < 1e-4
    assert len(null_rows) == 24
    assert measure_coordinate_displacement_A((0.0, 0.0, 0.0), (2.5, 0.0, 0.0)) == 2.5


def test_validator_rejects_quarantined_structure() -> None:
    verified, quarantined = load_structure_registries(ROOT / DEFAULT_ZIP_REL)
    assert "cry1_an139_phr" in quarantined
    assert "cry1_7dli" in verified
    res = validate_assay_row(
        {
            "compound_id": "ITBM_13188",
            "isoform": "CRY1",
            "structure_id": "cry1_an139_phr",
            "blind_id": "BLD_99",
            "matched_positive_control": "KL001",
            "matched_vehicle_control": "DMSO_0.1pct",
            "assay_protocol": "Per2-dLuc;CRY1-FLAG3;DSF;SPR;Xray_cocrystal",
        },
        set(),
        verified,
        quarantined,
    )
    assert res["slot_complete_ok"] == 0
    assert "quarantined_non_pdb_structure" in res["faults"]


def test_subagent_log_and_pending_claims() -> None:
    log_lines = [
        json.loads(line)
        for line in (ROOT / "research" / "subagents.jsonl").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    assert len(log_lines) == 2
    by_id = {r["id"]: r for r in log_lines}
    assert set(by_id) == {"sa_assay_panel", "sa_assay_controls"}
    owned_a = set(by_id["sa_assay_panel"]["task_boundaries"]["owned_paths"])
    owned_b = set(by_id["sa_assay_controls"]["task_boundaries"]["owned_paths"])
    assert owned_a.isdisjoint(owned_b)
    for rec in log_lines:
        assert rec["status"] == "completed"
        assert rec["read_only"] is False
        assert rec["effort_tier"] == "comparison"
        assert rec["wave"] == 1
        assert rec["tool_calls"] <= rec["task_boundaries"]["max_tool_calls"]
        for art in rec["artifact_paths"]:
            ap = ROOT / art
            assert ap.is_file() and ap.stat().st_size > 0

    pending = tomllib.loads((ROOT / "context.pending.toml").read_text(encoding="utf-8"))
    rels = pending.get("relationships") or []
    assert len(rels) >= 5
    assert all(r.get("family") == "wetlab_panel" for r in rels)


def test_adjudicated_claims_and_belief_outputs() -> None:
    claims_path = ROOT / "results" / "claims.json"
    belief_path = ROOT / "results" / "belief.json"
    assert claims_path.is_file()
    assert belief_path.is_file()
    claims = json.loads(claims_path.read_text(encoding="utf-8"))
    assert claims["n_spec_errors"] == 0
    assert claims["verdicts"].get("refuted", 0) == 0
    assert claims["verdicts"].get("unverifiable", 0) == 0
    assert claims["verdicts"].get("agrees", 0) == len(claims["relationships"])
    belief = json.loads(belief_path.read_text(encoding="utf-8"))
    untested_subjects = {
        c["subject"] for c in belief["claims"] if c.get("status") == "untested"
    }
    assert {"per2_dluc_activity_measured", "cocrystal_wa1_wa2_verified"}.issubset(untested_subjects)
