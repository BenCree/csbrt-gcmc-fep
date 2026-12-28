"""Unit, geometric ruler, sign-flip power-floor, and fair-share packing tests for ACT21 (cry1_cry2_minimax_dual_leads_spo_md)."""

from __future__ import annotations

import hashlib
from pathlib import Path
import random
import sys

import numpy as np
import pytest

EXP_DIR = Path(__file__).resolve().parents[1]
CLUSTER_DIR = EXP_DIR / "cluster"
SCRIPTS_DIR = EXP_DIR / "scripts"
CLAIMCHECK_DIR = Path("/home/ben/code/claimcheck")
for p in (str(CLUSTER_DIR), str(SCRIPTS_DIR), str(CLAIMCHECK_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from aggregate_minimax_dual import (  # noqa: E402
    evaluate_receptor_aligned_distance_ruler,
    proper_kabsch_rotation,
)
from check_minimax_dual_receipts import (  # noqa: E402
    _make_clean_arm_a_fixture,
    _make_clean_arm_b_fixture,
    _make_clean_qm_fixture,
    build_two_sided_fixtures,
    evaluate_arm_a_receipt,
    evaluate_arm_b_receipt,
    evaluate_qm_receipt,
)
from claimcheck.relate import sign_flip_mean_p, sign_flip_min_units  # noqa: E402
from stage_minimax_dual_inputs import (  # noqa: E402
    canonical_stage_null_from_task_id,
    verify_workload_scripts,
)


def test_two_sided_receipt_fixtures_8_clean_and_8_corrupt() -> None:
    clean_rows, corrupt_rows = build_two_sided_fixtures()
    assert len(clean_rows) == 8
    assert len(corrupt_rows) == 8
    assert all(r["accepted_ok"] == 1 for r in clean_rows), clean_rows
    assert all(r["falsely_accepted"] == 0 for r in corrupt_rows), corrupt_rows


def test_qm_arm_a_and_arm_b_evaluators_reject_specific_defects() -> None:
    # QM: reject float32 on MACE-POLAR-1M and reject m0 / g0 hosts or >1 requested CPU
    qm_bad_dtype = _make_clean_qm_fixture(0)
    qm_bad_dtype["dtype"] = "float32"
    ok_q1, r_q1 = evaluate_qm_receipt(qm_bad_dtype, expected_task_id=0)
    assert not ok_q1 and "mace_polar_not_float64_float32" in r_q1

    qm_bad_host = _make_clean_qm_fixture(1)
    qm_bad_host["host"] = "m0.thira.r-ccs27.riken.jp"
    qm_bad_host["cpus_requested"] = 4
    ok_q2, r_q2 = evaluate_qm_receipt(qm_bad_host, expected_task_id=1)
    assert not ok_q2
    assert "excluded_or_missing_qm_host_m0" in r_q2
    assert "idle_cpus_on_single_core_qm_4" in r_q2

    # Arm A: reject non-zero k_CA, wrong gamma_wat, and split protein
    a_bad = _make_clean_arm_a_fixture(0)
    a_bad["backbone_k_kj_mol_nm2"] = 100.0
    a_bad["gamma_wat"] = 0.25
    a_bad["protein_whole_ok"] = 0
    ok_a, r_a = evaluate_arm_a_receipt(a_bad, expected_task_id=0)
    assert not ok_a
    assert "nonzero_ca_restraint" in r_a
    assert "gamma_wat_not_1p0" in r_a
    assert "split_protein_pbc" in r_a

    # Arm B: reject dry_emptied or missing t0 WA1/WA2 occupancy or truncated 6250 frames
    b_bad = _make_clean_arm_b_fixture(0)
    b_bad["t0_wa1_wa2_occ"] = 0.5
    b_bad["n_dcd_frames"] = 1250
    ok_b, r_b = evaluate_arm_b_receipt(b_bad, expected_task_id=0)
    assert not ok_b
    assert "spo_hydrated_missing_t0_wa1_wa2_0.5" in r_b
    assert "truncated_or_mismatched_6250_dcd_frames" in r_b


def test_proper_kabsch_enforces_det_plus1_under_reflection() -> None:
    rng = np.random.default_rng(20261227)
    target = rng.normal(size=(24, 3)) * 8.0
    # Apply improper reflection (det = -1) across z-plane
    reflected = target @ np.diag([1.0, 1.0, -1.0]) + np.array([4.0, -3.0, 2.0])
    rot, det_v = proper_kabsch_rotation(reflected, target)
    assert abs(det_v - 1.0) < 1.0e-10
    assert abs(float(np.linalg.det(rot)) - 1.0) < 1.0e-10


def test_non_superposing_receptor_aligned_distance_ruler_recovers_offsets() -> None:
    rng = np.random.default_rng(20261228)
    ref_ca = rng.normal(size=(120, 3)) * 15.0
    ref_lig = rng.normal(size=(20, 3)) * 2.5
    for off_a in (2.0, 2.5, 3.0, 3.5, 4.0, 4.5):
        res = evaluate_receptor_aligned_distance_ruler(ref_ca, ref_lig, off_a)
        assert abs(res["kabsch_det"] - 1.0) < 1.0e-10
        assert res["abs_error_A"] < 1.0e-10
        # Broken self-superposing ligand RMSD erases rigid pocket translation to ~0.0 A
        assert res["broken_superposing_rmsd_A"] < 1.0e-10


def test_sign_flip_mean_n3_power_floor_n9_resolution_and_row_order_invariance() -> None:
    assert sign_flip_min_units(0.05) == 6

    # N = 3 per-isoform minimax cohort cannot reach significance at alpha = 0.05 (p_floor = 2/8 = 0.25)
    res_3 = sign_flip_mean_p([0.88, 0.91, 0.85])
    assert res_3["exact"] is True
    assert res_3["n_sign_patterns"] == 8
    assert abs(res_3["p_floor"] - 0.25) < 1.0e-12
    assert abs(res_3["p_value"] - 0.25) < 1.0e-12

    # N = 9 per-isoform combined cohort enumerates 2^9 = 512 sign patterns (p_floor = 2/512 = 0.00390625 < 0.05)
    vals_9 = [0.88, 0.91, 0.85, 0.61, 0.87, 0.89, 0.98, 0.77, 0.89]
    res_9 = sign_flip_mean_p(vals_9)
    assert res_9["exact"] is True
    assert res_9["n_sign_patterns"] == 512
    assert abs(res_9["p_floor"] - (2.0 / 512.0)) < 1.0e-12
    assert abs(res_9["p_value"] - (2.0 / 512.0)) < 1.0e-12

    # 14-task Stage-1 canonical null is strictly row-order invariant
    task_ids = (
        [f"qm_task_{i:02d}" for i in range(2)]
        + [f"arm_a_task_{i:02d}" for i in range(6)]
        + [f"arm_b_task_{i:02d}" for i in range(6)]
    )
    vals_orig = [canonical_stage_null_from_task_id(t) for t in task_ids]
    res_14_orig = sign_flip_mean_p(vals_orig)
    assert res_14_orig["exact"] is True
    assert res_14_orig["n_sign_patterns"] == 16384
    assert -0.35 < res_14_orig["estimate"] < 0.35
    assert res_14_orig["p_value"] > 0.10

    shuf_ids = list(task_ids)
    random.Random(20261227).shuffle(shuf_ids)
    vals_shuf = [canonical_stage_null_from_task_id(t) for t in shuf_ids]
    res_14_shuf = sign_flip_mean_p(vals_shuf)
    assert abs(res_14_shuf["estimate"] - res_14_orig["estimate"]) < 1.0e-12
    assert abs(res_14_shuf["p_value"] - res_14_orig["p_value"]) < 1.0e-12


def test_fair_share_packing_and_chunk250_memory_guards() -> None:
    checks = verify_workload_scripts(EXP_DIR)
    assert checks == {"qm_ok": True, "arm_a_ok": True, "arm_b_ok": True}


def test_csbrt_core_modules_unmodified() -> None:
    expected_sha256 = {
        "gci_rex.py": "05f0ecdb8b794e0c6bb6028dc7d5e7f0ae47dc615ebfdf3008ee5e2fffb67a9a",
        "cavity_dipole_loch.py": "00c587c07195653ae49b5a5975f4ad91f5ee368b93812638a52bd00b2c11e612",
        "spo_screened_voxel.py": "a1bda32f4e22da6e92c197f4fb4e7a6e8618cea55f570e9b32be4edd1d1066ba",
        "holo_gcmc.py": "102d1f7bf517df614ee1497f59fa7c9a24a2818943f30e00c06110b498a6e2ec",
    }
    csbrt_dir = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt")
    for fname, exp in expected_sha256.items():
        actual = hashlib.sha256((csbrt_dir / fname).read_bytes()).hexdigest()
        assert actual == exp, f"{fname} changed: {actual} != {exp}"


def test_all_8_staged_qm_cutouts_closed_shell_and_hydrated() -> None:
    import json
    from run_qm_minimax_batch import build_capped_pocket_cutout, sum_atomic_numbers

    qm_json = EXP_DIR / "data" / "staged_qm_minimax_8poses.json"
    if not qm_json.is_file():
        pytest.skip("Stage-1 outputs not yet generated")
    doc = json.loads(qm_json.read_text(encoding="utf-8"))
    assert len(doc["poses"]) == 8
    ver_root = Path("/home/ben/code/shared/data/cry1_cry2_verified_structures")
    for p_rec in doc["poses"]:
        sid = str(p_rec["structure_id"])
        sdir = ver_root / "structures" / sid
        hyd_rel = str(p_rec.get("hydrated_pdb_rel") or "")
        hyd_p = (EXP_DIR / "data" / hyd_rel) if hyd_rel else None
        cut = build_capped_pocket_cutout(
            sdir,
            list(p_rec["symbols"]),
            np.asarray(p_rec["xyz_native_A"], dtype=float),
            int(p_rec["ligand_charge_e"]),
            cutoff_a=5.0,
            hydrated_pdb_override=hyd_p,
        )
        w_syms = [s for w in cut["waters"] for s in w["symbols"]]
        z_tot = sum_atomic_numbers(cut["prot_symbols"] + w_syms + cut["lig_symbols"])
        q_tot = int(cut["prot_charge"]) + int(cut["lig_charge"])
        assert (z_tot - q_tot) % 2 == 0, f"Odd electrons on {p_rec['complex_id']}: Z={z_tot} Q={q_tot}"
        assert len(cut["waters"]) >= 1, f"Zero pocket waters in cutout for {p_rec['complex_id']}"
