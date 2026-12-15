"""Unit tests for Guard-8 paper GPU-hour reconciliation logic and row-order invariance."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import reconcile_paper_gpu_cost as mod


def test_parse_gres_gpu_variants() -> None:
    assert mod.parse_gres_gpu("billing=8,cpu=8,gres/gpu=1,mem=32G,node=1") == 1
    assert mod.parse_gres_gpu("cpu=4,gres/gpu:rtx4090:2,mem=64G") == 2
    assert mod.parse_gres_gpu("billing=4,cpu=4,mem=8G,node=1") == 0


def test_planted_corrupt_receipts_all_refused() -> None:
    rows = mod.build_planted_corrupt_receipts()
    assert len(rows) == 8
    assert all(r["accepted_ok"] == 0 for r in rows), rows


def test_valid_receipt_accepted() -> None:
    ok, reason = mod.validate_cost_receipt({
        "task_uid": "valid_01",
        "status": "completed",
        "has_end_timestamp": True,
        "wall_seconds": 5400.0,
        "gres_gpu": 1,
        "gpu_hours": 1.5,
    })
    assert ok and reason == "ok"


def test_permutation_is_row_order_invariant() -> None:
    rows_a = [
        {"experiment_id": "exp_a", "completed_gpu_hours": 1.0},
        {"experiment_id": "exp_b", "completed_gpu_hours": 10.0},
        {"experiment_id": "exp_c", "completed_gpu_hours": 100.0},
        {"experiment_id": "exp_d", "completed_gpu_hours": 0.0},
    ]
    rows_b = list(reversed(rows_a))
    assert mod.permute_stage_costs_deterministically(rows_a) == mod.permute_stage_costs_deterministically(rows_b)
