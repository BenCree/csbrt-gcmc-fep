"""Cost is wall clock times GPUs allocated, from the completed attempt, with the
failed attempts kept apart; a known table gives a known projection."""

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import cost_table as ct  # noqa: E402


def test_gpu_count_parsing():
    assert ct.gpus("billing=8,cpu=8,gres/gpu=1,mem=32G,node=1") == 1
    assert ct.gpus("cpu=8,gres/gpu:a100=2,mem=32G") == 2
    assert ct.gpus("cpu=8,mem=32G") == 0


def test_parse_and_project(tmp_path):
    sacct = tmp_path / "s.psv"
    sacct.write_text(
        "JobID|State|Elapsed|ElapsedRaw|AllocTRES|NodeList\n"
        "65970_0|FAILED|00:01:00|60|gres/gpu=1|k0\n"
        "66026_0|COMPLETED|02:00:00|7200|gres/gpu=1|k1\n"
        "66104_0|COMPLETED|04:00:00|14400|gres/gpu=2|i0\n"
        "66135_0|COMPLETED|03:00:00|10800|gres/gpu=1|k2\n"
        "66026_1|COMPLETED|01:00:00|3600|gres/gpu=1|h0\n"
        "66104_1|COMPLETED|01:00:00|3600|gres/gpu=1|h0\n"
        "66135_1|COMPLETED|01:00:00|3600|gres/gpu=1|h0\n"
        "66135_2|COMPLETED|01:00:00|3600|gres/gpu=1|h0\n"
        "99999_0|COMPLETED|10:00:00|36000|gres/gpu=1|k1\n"
    )
    tasks = ct.parse_sacct(sacct)
    assert len(tasks) == 8  # the foreign job is ignored
    two_gpu = [t for t in tasks if t["job"] == "66104" and t["task"] == 0][0]
    assert two_gpu["gpu_hours"] == pytest.approx(8.0)
    rows = ct.per_edge(tasks, {0: "e0", 1: "e1", 2: "e2"})
    e0 = [r for r in rows if r["edge_id"] == "e0"][0]
    assert e0["gpu_hours_completed"] == pytest.approx((2 + 8 + 3) / 3, abs=1e-3)
    assert e0["gpu_hours_all_attempts"] == pytest.approx((2 + 1 / 60 + 8 + 3) / 3, abs=1e-3)
    assert e0["gpu_hours_completed_ada"] == pytest.approx(2.5)
    summary = ct.summary("5ns", rows, tasks)
    done = [s for s in summary if s["quantity"] == "gpu_hours_completed"][0]
    assert done["projected_gpu_hours_153_runs"] == pytest.approx(done["mean_per_run"] * 153, rel=1e-3)
    assert done["ci_lo"] <= done["mean_per_run"] <= done["ci_hi"]
    failed = [s for s in summary if s["quantity"] == "gpu_hours_in_attempts_not_completed"][0]
    assert failed["projected_gpu_hours_153_runs"] == pytest.approx(1 / 60, abs=1e-2)


def test_constant_costs_give_a_zero_width_interval():
    mean, lo, hi = ct.boot_mean([2.0, 2.0, 2.0, 2.0])
    assert mean == lo == hi == 2.0
