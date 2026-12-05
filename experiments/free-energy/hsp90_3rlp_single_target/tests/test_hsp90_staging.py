"""Two-sided unit tests for 3RLP crystal-water restoration, staging, and acceptance checks."""

from __future__ import annotations

import csv
import importlib.util
from pathlib import Path
import sys
import tempfile

import pytest


EXP_DIR = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = EXP_DIR / "scripts"
CLUSTER_DIR = EXP_DIR / "cluster"
CSBRT_SRC = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt")
HSP90_DIR = Path("/home/ben/code/shared/data/benchmarks/IndustryBenchmarks2024/industry_benchmarks/input_structures/prepared_structures/water_set/hsp90_kung")
RCSB_3RLP = Path("/home/ben/code/projects/free-energy/experiments/water_regime_atlas/data/rcsb/3RLP.pdb")
ATLAS_EDGES = Path("/home/ben/code/projects/free-energy/experiments/water_regime_atlas/data/waterset_edges.csv")


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


stage_mod = _load_module("stage_hsp90_3rlp", SCRIPTS_DIR / "stage_hsp90_3rlp.py")
check_mod = _load_module("check_hsp90_run", CLUSTER_DIR / "check_hsp90_run.py")
fix_mod = _load_module("run_acceptance_fixtures", SCRIPTS_DIR / "run_acceptance_fixtures.py")


def test_3rlp_restores_three_buried_waters_and_rejects_bad_rmsd() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        out_pdb = Path(tmp) / "crystal.pdb"
        info = stage_mod.restore_stripped_buried_3rlp_waters(
            HSP90_DIR / "protein.pdb",
            RCSB_3RLP,
            HSP90_DIR / "ligands.sdf",
            out_pdb,
        )
        assert info["ca_rmsd_a"] <= 0.01
        assert info["n_restored_buried_waters"] == 3
        assert info["min_restored_water_receptor_dist_a"] >= 2.0
        assert out_pdb.is_file()

        # Negative test: negative RMSD threshold rejects alignment.
        with pytest.raises(ValueError, match="exceeds threshold"):
            stage_mod.restore_stripped_buried_3rlp_waters(
                HSP90_DIR / "protein.pdb",
                RCSB_3RLP,
                HSP90_DIR / "ligands.sdf",
                Path(tmp) / "reject.pdb",
                ca_rmsd_max_a=-0.1,
            )


def test_stage_script_builds_13_edges_12_slice_and_260_full_tasks() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        out_dir = Path(tmp) / "data"
        fig_path = Path(tmp) / "fig.png"
        stage_mod.main([
            "--hsp90-dir", str(HSP90_DIR),
            "--rcsb-3rlp", str(RCSB_3RLP),
            "--atlas-edges", str(ATLAS_EDGES),
            "--csbrt-src", str(CSBRT_SRC),
            "--out-dir", str(out_dir),
            "--figure", str(fig_path),
        ])
        assert fig_path.is_file()
        assert fig_path.with_suffix(".commentary.md").is_file()
        with (out_dir / "edges.csv").open(newline="", encoding="utf-8") as fh:
            edges = list(csv.DictReader(fh))
        assert len(edges) == 13
        assert all(int(r["all_4_modes_staged_ok"]) == 1 for r in edges)
        assert sum(int(r["ring_breaking_edge"]) for r in edges) == 2

        with (out_dir / "manifests" / "slice_12_tasks.tsv").open(newline="", encoding="utf-8") as fh:
            slice_rows = list(csv.DictReader(fh, delimiter="\t"))
        assert len(slice_rows) == 12
        assert len({r["run_seed"] for r in slice_rows}) == 12

        with (out_dir / "manifests" / "full_260_tasks.tsv").open(newline="", encoding="utf-8") as fh:
            full_rows = list(csv.DictReader(fh, delimiter="\t"))
        assert len(full_rows) == 260
        assert len({r["run_seed"] for r in full_rows}) == 260


def test_acceptance_checker_two_sided_fixtures() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        clean_dir = tmp_path / "clean"
        fix_mod.write_clean_run(clean_dir, water_mode="gcmc_active", seed=42, allow_rb=True)
        probs_clean, facts = check_mod.check_run(
            clean_dir,
            expected_config_sha=fix_mod.PINNED_SHA,
            expected_water_mode="gcmc_active",
            expected_allow_ring_breaking=True,
        )
        assert probs_clean == []
        assert facts["ddg"] == pytest.approx(-1.25)

        for defect in (
            "missing_seed_ledger",
            "wrong_water_mode",
            "nonzero_charge_change",
            "unverified_leg_frame",
            "nan_ddg",
            "frame_digest_mismatch",
            "nonpositive_run_seed",
            "seed_readback_mismatch",
        ):
            bad_dir = tmp_path / f"bad_{defect}"
            fix_mod.write_clean_run(bad_dir, water_mode="gcmc_active", seed=42, allow_rb=True)
            fix_mod.inject_defect(bad_dir, defect)
            probs_bad, _ = check_mod.check_run(
                bad_dir,
                expected_config_sha=fix_mod.PINNED_SHA,
                expected_water_mode="gcmc_active",
            )
            assert len(probs_bad) >= 1, f"Expected defect {defect} to be refused"
