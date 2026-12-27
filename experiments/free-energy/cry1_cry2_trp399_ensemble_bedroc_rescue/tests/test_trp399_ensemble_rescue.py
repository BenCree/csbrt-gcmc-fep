"""Verification tests for Experiment F2 (cry1_cry2_trp399_ensemble_bedroc_rescue)."""

from __future__ import annotations

import csv
import json
import math
import tomllib
from pathlib import Path

from claimcheck.belief import BeliefGraph

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
BASIN_FILES = [
    ("basin_in_252.csv", "Trp-in", {"6LUE", "7V8Z"}),
    ("basin_mid_252.csv", "Trp-mid", {"6KX4", "4I6E"}),
    ("basin_out_252.csv", "Trp-out", {"7DLI", "7EJ9"}),
    ("basin_chi2_252.csv", "flipped-chi2", {"6KX7", "6KX8"}),
]
ALLOWED_PDBS = {"6LUE", "7V8Z", "6KX4", "4I6E", "7DLI", "7EJ9", "6KX7", "6KX8"}
QUARANTINED_TEMPLATES = {
    "cry1_an139_new",
    "cry1_an139_phr",
    "cry1_an174",
    "cry1_h08",
    "cry1_tboc_fl",
    "cry1_tboc_phr",
}


def _read_csv(name: str) -> list[dict[str, str]]:
    with (DATA / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def test_four_basin_manifests_complete_disjoint_and_reconciled() -> None:
    all_tasks: list[str] = []
    all_seeds: list[int] = []
    all_batches: list[str] = []
    total_gpu_h = 0.0

    for fname, basin, expected_pdbs in BASIN_FILES:
        rows = _read_csv(fname)
        assert len(rows) == 252, f"{fname}: expected 252 rows"
        cry1 = [r for r in rows if r["isoform"] == "CRY1"]
        cry2 = [r for r in rows if r["isoform"] == "CRY2"]
        assert len(cry1) == 129
        assert len(cry2) == 123
        assert {r["rotamer_basin"] for r in rows} == {basin}
        assert {r["rcsb_pdb_code"] for r in rows} == expected_pdbs
        assert {r["rcsb_pdb_code"] for r in rows}.issubset(ALLOWED_PDBS)
        assert not ({r["template_id"] for r in rows} & QUARANTINED_TEMPLATES)
        for r in rows:
            assert all(v != "" and v.lower() != "nan" for v in r.values())
            assert int(r["pack_k"]) == 6
            assert math.isclose(float(r["spo_relax_ns"]), 0.8)
            assert int(r["staged_ok"]) == 1
            assert int(r["gpu_hours_reconciled_ok"]) == 1
            assert int(r["rcsb_receptor_verified_ok"]) == 1
            ws = float(r["wall_seconds_planned"])
            ggpu = int(r["gres_gpu"])
            gh = float(r["gpu_hours_planned"])
            assert abs(gh - ws * ggpu / 3600.0) < 1e-6
            all_tasks.append(r["task_id"])
            all_seeds.append(int(r["seed"]))
            all_batches.append(r["packed_batch_id"])
            total_gpu_h += gh

    assert len(all_tasks) == 1008
    assert len(set(all_tasks)) == 1008
    assert len(set(all_seeds)) == 1008
    assert len(set(all_batches)) == 168
    assert abs(total_gpu_h - 82.80) < 1e-4


def test_controls_and_tip_offset_known_answer() -> None:
    bad = _read_csv("planted_ensemble_bad_8.csv")
    clean = _read_csv("clean_ensemble_fixtures_8.csv")
    offsets = _read_csv("chi_offset_ka_8.csv")
    assert len(bad) == 8
    assert len(clean) == 8
    assert len(offsets) == 8
    assert sum(int(r["falsely_accepted"]) for r in bad) == 0
    assert sum(int(r["accepted_ok"]) for r in clean) == 8
    assert {r["rcsb_pdb_code"] for r in clean} == ALLOWED_PDBS
    vals = [float(r["recovered_offset_A"]) for r in offsets]
    mean_off = sum(vals) / len(vals)
    assert abs(mean_off - 2.50) < 0.001
    assert len(set(vals)) > 1
    for tbl in (bad, clean, offsets):
        for r in tbl:
            assert all(v != "" and v.lower() != "nan" for v in r.values())


def test_belief_supersedes_stops_rigid_refutation_caveat() -> None:
    bg = BeliefGraph.from_project(ROOT)
    rigid_cavs = bg.caveats_on("legacy_rigid_bedroc20_screen")
    ens_cavs = bg.caveats_on("f2_prospective_bedroc_rescue")
    staging_cavs = bg.caveats_on("f2_staging_readiness")

    assert any(
        c["status"] == "falsified" and c["subject"] == "rigid_0p85_crossdock_shyd"
        for c in rigid_cavs
    ), f"expected falsified caveat on legacy_rigid_bedroc20_screen, got {rigid_cavs}"
    assert not any(
        c["status"] == "falsified" and c["subject"] == "rigid_0p85_crossdock_shyd"
        for c in ens_cavs
    ), f"rigid falsified caveat leaked across supersedes: {ens_cavs}"
    assert "rigid_0p85_crossdock_shyd" not in bg.in_doubt("trp399_rotamer_ensemble_score")
    assert staging_cavs == []
    assert any(
        c["status"] == "untested" and "ensemble_rescues_cry1_bedroc20_vs_dry" in c.get("note", "")
        for c in ens_cavs
    ), f"expected prospective untested caveat on ensemble artefact, got {ens_cavs}"


def test_claims_json_and_pending_toml_and_no_fabricated_bedroc() -> None:
    claims = json.loads((ROOT / "results" / "claims.json").read_text(encoding="utf-8"))
    assert claims["n_spec_errors"] == 0
    assert claims["verdicts"].get("refuted", 0) == 0
    assert claims["verdicts"].get("unverifiable", 0) == 0

    pending = tomllib.loads((ROOT / "context.pending.toml").read_text(encoding="utf-8"))
    rels = pending["relationships"]
    assert len(rels) >= 8
    assert all(r.get("family") == "trp_ensemble_f2" for r in rels)
    methods = {r["method"] for r in rels}
    assert {"bedroc_difference", "roc_auc_difference"}.issubset(methods)

    # Confirm no docking/BEDROC result CSVs were fabricated in data/.
    data_names = {p.name.lower() for p in DATA.glob("*.csv")}
    assert not any("bedroc" in n or "docked" in n or "scores" in n for n in data_names)


def test_subagents_log_five_disjoint_wave1_complex() -> None:
    lines = [
        json.loads(line)
        for line in (ROOT / "research" / "subagents.jsonl").read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    assert len(lines) == 5
    seen_owned: set[str] = set()
    for rec in lines:
        assert rec["wave"] == 1
        assert rec["effort_tier"] == "complex"
        assert rec["status"] == "completed"
        assert rec["read_only"] is False
        assert 6 <= rec["tool_calls"] <= 12
        assert rec["task_boundaries"]["max_tool_calls"] == 20
        owned = set(rec["task_boundaries"]["owned_paths"])
        excl = set(rec["task_boundaries"]["excluded_paths"])
        assert not (owned & excl)
        assert not (owned & seen_owned)
        seen_owned.update(owned)
        for art in rec["artifact_paths"]:
            p = ROOT / art
            assert p.is_file() and p.stat().st_size > 0
