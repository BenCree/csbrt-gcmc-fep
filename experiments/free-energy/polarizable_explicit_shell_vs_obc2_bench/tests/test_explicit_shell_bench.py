"""Unit and artifact verification tests for F5 (polarizable_explicit_shell_vs_obc2_bench)."""
from __future__ import annotations

import collections
import csv
import math
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT / "scripts"))

import stage_controls  # noqa: E402
import stage_cry_shells  # noqa: E402
import stage_waterset_shells  # noqa: E402


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert rows, f"{path} is empty"
    for idx, row in enumerate(rows):
        for k, v in row.items():
            assert v is not None and v.strip() != "", f"{path} row {idx} col {k!r} is empty"
            low = v.strip().lower()
            assert low not in {"nan", "inf", "-inf"}, (
                f"{path} row {idx} col {k!r} has non-finite token {v!r}"
            )
            if low == "none":
                assert k == "ligand" and row.get("state") == "apo", (
                    f"{path} row {idx} col {k!r} unexpectedly contains 'none'"
                )
    return rows


def test_waterset_76_manifest_counts_and_invariants():
    rows = _read_csv(DATA / "waterset_76_shells.csv")
    assert len(rows) == 76
    counts = collections.Counter(r["target"] for r in rows)
    assert dict(counts) == stage_waterset_shells.EXPECTED_TARGET_COUNTS

    ids = {r["complex_id"] for r in rows}
    seeds = {int(r["rng_seed"]) for r in rows}
    assert len(ids) == 76
    assert len(seeds) == 76
    assert all(s > 0 for s in seeds)

    for r in rows:
        assert float(r["shell_radius_A"]) == 6.0
        assert int(r["n_spo_gcmc_frames"]) == 20
        assert int(r["pbc_enabled"]) == 1
        assert int(r["obc2_enabled"]) == 0
        assert int(r["staged_ok"]) == 1
        wall_s = float(r["wall_seconds"])
        gres = int(r["gres_gpu"])
        k_pack = int(r["k_packed"])
        gpu_h = float(r["gpu_hours"])
        assert abs(gpu_h - wall_s * gres / (3600.0 * k_pack)) < 1e-6
        assert int(r["guard8_reconciled_ok"]) == 1


def test_cry_18_strict_pdb_filter_excludes_quarantined():
    rows = _read_csv(DATA / "cry_18_shells.csv")
    assert len(rows) == 18

    cry1 = {r["pdb_id"] for r in rows if r["isoform"] == "CRY1"}
    cry2 = {r["pdb_id"] for r in rows if r["isoform"] == "CRY2"}
    assert cry1 == stage_cry_shells.ALLOWED_CRY1_PDBS
    assert cry2 == stage_cry_shells.ALLOWED_CRY2_PDBS
    assert len(cry1) == 10 and len(cry2) == 8

    for r in rows:
        blob = f"{r['structure_id']} {r['pdb_id']} {r['ligand']} {r['pocket']}".lower()
        for tok in ("an139", "an174", "tboc", "h08"):
            assert tok not in blob, f"quarantined token {tok!r} leaked into {r['structure_id']}"
        assert int(r["is_deposited_pdb"]) == 1
        assert int(r["is_quarantined_non_pdb"]) == 0
        assert int(r["strict_pdb_ok"]) == 1
        assert float(r["shell_radius_A"]) == 6.0
        assert int(r["n_spo_gcmc_frames"]) == 20
        assert int(r["pbc_enabled"]) == 1
        assert int(r["obc2_enabled"]) == 0
        wall_s = float(r["wall_seconds"])
        gres = int(r["gres_gpu"])
        k_pack = int(r["k_packed"])
        gpu_h = float(r["gpu_hours"])
        assert abs(gpu_h - wall_s * gres / (3600.0 * k_pack)) < 1e-6
        assert int(r["guard8_reconciled_ok"]) == 1


def test_global_seed_disjointness_and_gpu_hour_budget():
    ws = _read_csv(DATA / "waterset_76_shells.csv")
    cry = _read_csv(DATA / "cry_18_shells.csv")
    ws_seeds = {int(r["rng_seed"]) for r in ws}
    cry_seeds = {int(r["rng_seed"]) for r in cry}
    assert ws_seeds.isdisjoint(cry_seeds)
    assert len(ws_seeds | cry_seeds) == 94

    gcmc_h = sum(float(r["wall_seconds_gcmc"]) for r in ws + cry) / 3600.0
    mlip_h = sum(float(r["wall_seconds_mlip"]) for r in ws + cry) / 3600.0
    total_h = sum(float(r["gpu_hours"]) for r in ws + cry)
    assert math.isclose(gcmc_h, 14.10, abs_tol=1e-4)
    assert math.isclose(mlip_h, 2.30, abs_tol=1e-4)
    assert math.isclose(total_h, 16.40, abs_tol=1e-4)


def test_controls_and_offset_known_answer():
    defects = _read_csv(DATA / "planted_shell_defects_8.csv")
    cleans = _read_csv(DATA / "clean_shell_fixtures_8.csv")
    offsets = _read_csv(DATA / "offset_ka_8.csv")
    assert len(defects) == 8
    assert len(cleans) == 8
    assert len(offsets) == 8

    assert sum(int(r["falsely_accepted"]) for r in defects) == 0
    assert sum(int(r["accepted_ok"]) for r in cleans) == 8
    assert any(int(r["k_packed"]) > 1 for r in cleans)

    for r in defects:
        ok, reason = stage_controls.validate_shell_fixture(r)
        assert not ok and reason != "ok"
    for r in cleans:
        ok, reason = stage_controls.validate_shell_fixture(r)
        assert ok and reason == "ok"

    vals = [float(r["recovered_offset_A"]) for r in offsets]
    mean_val = sum(vals) / len(vals)
    assert abs(mean_val - 2.50) < 0.002
    assert len(set(vals)) > 1
    assert all(int(r["pdb_roundtrip_ok"]) == 1 for r in offsets)


def test_pending_toml_and_launch_doc():
    pending = tomllib.loads((ROOT / "context.pending.toml").read_text(encoding="utf-8"))
    rels = pending["relationships"]
    methods = {r["method"] for r in rels}
    assert {"spearman_difference", "mae_difference", "mean"}.issubset(methods)
    assert all(r.get("family") == "explicit_shell_f5" for r in rels)

    launch = (ROOT / "cluster" / "LAUNCH_4090.md").read_text(encoding="utf-8")
    for token in ("jobreg.py submit", "--question", "--expect", "--check", "launchcheck", "--after 60", "--early", "16.40 GPU-h", "j0", "j1"):
        assert token in launch, f"LAUNCH_4090.md missing {token!r}"
