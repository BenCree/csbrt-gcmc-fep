"""Two-sided pytest suite for the master GCMC all-figures zip pipeline."""

from __future__ import annotations

import sys
from pathlib import Path

EXP_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP_DIR / "scripts"))

import build_all_figures_zip as mod  # noqa: E402


def test_all_18_experiment_directories_exist_and_have_context() -> None:
    assert len(mod.EXPERIMENTS) == 18
    names = {p.name for _, p in mod.EXPERIMENTS}
    expected_defense = {
        "spo_voxel_screened_water_fix",
        "cry1_cry2_unconfounded_apo_holo_gci",
        "cry1_cry2_packing_ablation_and_cry2_bench",
        "cry1_cry2_top6_assay_leads_spo_md",
        "polarizable_vs_fixedcharge_threebody_bench",
        "ev71_spo_bidirectional_hysteresis_closure",
    }
    assert expected_defense.issubset(names)
    for _, exp_dir in mod.EXPERIMENTS:
        assert exp_dir.is_dir(), exp_dir
        assert (exp_dir / "context.toml").is_file(), exp_dir


def test_clean_and_planted_defect_fixtures_two_sided() -> None:
    clean_rows, defect_rows = mod.run_clean_and_defect_fixtures()
    assert len(clean_rows) == 10
    assert len(defect_rows) == 10
    assert all(r["accepted"] == 1 for r in clean_rows), clean_rows
    assert all(r["accepted"] == 0 for r in defect_rows), defect_rows
