"""Unit and staging tests for hsp90_3rlp_openfe OpenFE RelativeHybridTopologyProtocol."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import sys

import pytest

EXP_DIR = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = EXP_DIR / "scripts"
CLUSTER_DIR = EXP_DIR / "cluster"
CSBRT_SRC = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt")
WATER_SET_HSP90 = Path(
    "/home/ben/code/shared/data/benchmarks/IndustryBenchmarks2024/industry_benchmarks/input_structures/prepared_structures/water_set/hsp90_kung"
)
RCSB_3RLP = Path("/home/ben/code/projects/free-energy/experiments/water_regime_atlas/data/rcsb/3RLP.pdb")
ATLAS_EDGES = Path("/home/ben/code/projects/free-energy/experiments/water_regime_atlas/data/waterset_edges.csv")

for mod_dir in (SCRIPTS_DIR, CLUSTER_DIR, CSBRT_SRC):
    if str(mod_dir) not in sys.path:
        sys.path.insert(0, str(mod_dir))

import check_hsp90_openfe_run as checker
import run_openfe_acceptance_fixtures as fixtures
import stage_hsp90_openfe as stager
import prepare_fep
import run_fep_leg


def test_restore_3rlp_and_prepare_ring_breaking_openfe_dry_run(tmp_path: Path) -> None:
    crystal_raw = tmp_path / "crystal_raw.pdb"
    restore_info = stager.restore_stripped_buried_3rlp_waters(
        WATER_SET_HSP90 / "protein.pdb",
        RCSB_3RLP,
        WATER_SET_HSP90 / "ligands.sdf",
        crystal_raw,
    )
    assert restore_info["ca_rmsd_a"] <= 0.05
    assert restore_info["n_restored_buried_waters"] == 3
    assert restore_info["min_restored_water_receptor_dist_a"] >= 2.0

    # Test crystal_retained + ring-breaking edge (cmpd 9 -> cmpd 7) + dry-run hybrid setup
    rb_setup = tmp_path / "rb_crystal_setup"
    slice_yaml = CLUSTER_DIR / "configs" / "openfe_slice_settings.yaml"
    cx, cy, cz = restore_info["restored_centroid_angstrom"]
    prepare_fep.main([
        "--receptor-pdb", str(crystal_raw),
        "--water-mode", "crystal_retained",
        "--graphml", str(WATER_SET_HSP90 / "ligand_network.graphml"),
        "--edge-id", "hsp90_cmpd_9__to__cmpd_7",
        "--state-a", "cmpd 9",
        "--state-b", "cmpd 7",
        "--settings", str(slice_yaml),
        "--pocket-centre", f"{cx},{cy},{cz}",
        "--allow-ring-breaking",
        "--output-dir", str(rb_setup),
    ])

    prep_marker = json.loads((rb_setup / "fep_preparation.complete.json").read_text(encoding="utf-8"))
    assert prep_marker["status"] == "completed"
    assert prep_marker["chg_diff"] == 0
    assert prep_marker["pocket_waters_6a"] == 3
    assert prep_marker["retained_waters_in_receptor_pdb"] >= 3
    assert prep_marker["settings_sha256"] == hashlib.sha256(slice_yaml.read_bytes()).hexdigest()

    bound_dry = tmp_path / "bound_dry"
    free_dry = tmp_path / "free_dry"
    run_fep_leg.main([
        "--transformation", str(rb_setup / "complex_transformation.json"),
        "--leg", "bound",
        "--output-dir", str(bound_dry),
        "--platform", "CPU",
        "--dry-run",
    ])
    run_fep_leg.main([
        "--transformation", str(rb_setup / "solvent_transformation.json"),
        "--leg", "free",
        "--output-dir", str(free_dry),
        "--platform", "CPU",
        "--dry-run",
    ])
    bound_sum = json.loads((bound_dry / "dry_run_summary.json").read_text(encoding="utf-8"))
    free_sum = json.loads((free_dry / "dry_run_summary.json").read_text(encoding="utf-8"))
    assert abs(float(bound_sum["built_system_net_charge_e"])) <= 1.0e-2
    assert abs(float(free_sum["built_system_net_charge_e"])) <= 1.0e-2
    assert bound_sum["n_lambda_windows"] == 11
    assert free_sum["n_lambda_windows"] == 11

    # Verify free leg periodic box is large enough for OpenMM NonbondedForce Context creation.
    import gufe
    import openmm
    from openfe.protocols.openmm_utils.serialization import deserialize

    sol_tx = gufe.Transformation.from_json(file=rb_setup / "solvent_transformation.json")
    assert float(sol_tx.protocol.settings.solvation_settings.solvent_padding.m) >= 1.5
    free_sys = deserialize(next((free_dry / "dry_shared").rglob("hybrid_system.xml.bz2")))
    free_ctx = openmm.Context(
        free_sys,
        openmm.VerletIntegrator(0.002),
        openmm.Platform.getPlatformByName("CPU"),
    )
    del free_ctx

    # Verify unseeded_dry strips all waters cleanly on dewet_structural edge
    dry_setup = tmp_path / "dewet_dry_setup"
    prepare_fep.main([
        "--receptor-pdb", str(crystal_raw),
        "--water-mode", "unseeded_dry",
        "--graphml", str(WATER_SET_HSP90 / "ligand_network.graphml"),
        "--edge-id", "hsp90_cmpd_12__to__cmpd_10",
        "--state-a", "cmpd 12",
        "--state-b", "cmpd 10",
        "--settings", str(slice_yaml),
        "--pocket-centre", f"{cx},{cy},{cz}",
        "--output-dir", str(dry_setup),
    ])
    dry_marker = json.loads((dry_setup / "fep_preparation.complete.json").read_text(encoding="utf-8"))
    assert dry_marker["retained_waters_in_receptor_pdb"] == 0
    assert dry_marker["pocket_waters_6a"] == 0


def test_acceptance_checker_two_sided(tmp_path: Path) -> None:
    fixtures.main(["--checker", str(CLUSTER_DIR / "check_hsp90_openfe_run.py"), "--out-dir", str(tmp_path)])
    corrupt_rows = list(csv.DictReader((tmp_path / "acceptance_corrupted.csv").open(encoding="utf-8")))
    clean_rows = list(csv.DictReader((tmp_path / "acceptance_clean.csv").open(encoding="utf-8")))
    assert len(corrupt_rows) == 8
    assert all(int(r["refused"]) == 1 for r in corrupt_rows)
    assert len(clean_rows) == 8
    assert all(int(r["refused"]) == 0 for r in clean_rows)


def test_cross_replicate_uniqueness_refusal(tmp_path: Path) -> None:
    manifest = tmp_path / "dup.tsv"
    manifest.write_text(
        "task\tedge_index\tedge_id\twater_mode\treplicate\trun_seed\tgcmc_seed\tregime\tallow_ring_breaking\n"
        "0\t0\thsp90_cmpd_9__to__cmpd_7\tgcmc_seeded\t1\t1001\t2001\tlabile\t1\n"
        "1\t0\thsp90_cmpd_9__to__cmpd_7\tgcmc_seeded\t2\t1001\t2002\tlabile\t1\n",
        encoding="utf-8",
    )
    for rep in (1, 2):
        rdir = tmp_path / "runs" / "gcmc_seeded" / f"rep{rep}" / "hsp90_cmpd_9__to__cmpd_7"
        fixtures.write_clean_openfe_run(rdir, water_mode="gcmc_seeded", seed=1001, allow_rb=True)
    rc = checker.main([
        "--manifest", str(manifest),
        "--root", str(tmp_path),
        "--runs-subdir", "runs",
        "--expected-config-sha", fixtures.PINNED_SHA,
        "--all",
    ])
    assert rc != 0
