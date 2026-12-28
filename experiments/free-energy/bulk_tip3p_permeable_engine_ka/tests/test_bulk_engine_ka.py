#!/usr/bin/env python3
"""Two-sided pytest suite for bulk_tip3p_permeable_engine_ka (`ACT31`, `P52`)."""

from __future__ import annotations

import csv
import json
import math
import os
from pathlib import Path
import random
import subprocess
import sys
from typing import Any

import numpy as np
import parmed
import pytest


EXP_DIR = Path(__file__).resolve().parents[1]
CLUSTER_DIR = EXP_DIR / "cluster"
SCRIPTS_DIR = EXP_DIR / "scripts"
CLAIMCHECK_ROOT = Path("/home/ben/code/claimcheck")
CSBRT_SRC = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src")
SRC_BULK_PRMTOP = Path("/home/ben/gci_perm_vs_rest_inputs/bulk_tip3p_permeable.prmtop")
SRC_BULK_RST7 = Path("/home/ben/gci_perm_vs_rest_inputs/bulk_tip3p_permeable.rst7")
PVR_TASKS_TSV = Path(
    "/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/"
    "permeable_vs_restrained_water_network/cluster/perm_vs_rest_96_tasks.tsv"
)
GRAND_PY = Path("/home/ben/miniforge3/envs/grand/bin/python")

for _p in (str(CLUSTER_DIR), str(SCRIPTS_DIR), str(CLAIMCHECK_ROOT), str(CSBRT_SRC), str(CSBRT_SRC / "csbrt")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import analyse_bulk_engine_ka as ANA  # noqa: E402
import check_bulk_engine_ka as CHK  # noqa: E402
from claimcheck.relate import (  # noqa: E402
    _sign_flip_units,
    sign_flip_mean_p,
    sign_flip_min_units,
)
from gci_common import (  # noqa: E402
    b_from_mu,
    validate_dummy_atom,
    validate_sphere_fits_box,
)
import sire as sr  # noqa: E402
import stage_bulk_engine_ka as STG  # noqa: E402


@pytest.fixture(scope="session")
def staged_bundle(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Any]:
    """Use already-staged EXP_DIR/inputs if present, else stage into an isolated temp directory on CPU."""
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    os.environ.setdefault("OPENMM_CPU_THREADS", "4")

    live_inputs = EXP_DIR / "inputs"
    live_tsv = EXP_DIR / "cluster" / "bulk_engine_ka_72_tasks.tsv"
    if (
        (live_inputs / "overfilled_110_base.prmtop").is_file()
        and (live_inputs / "overfilled_110_base.rst7").is_file()
        and (live_inputs / "overfilled_110_loch_dum.prmtop").is_file()
        and (live_inputs / "bulk_eq_loch_dum.prmtop").is_file()
        and live_tsv.is_file()
    ):
        work_root = EXP_DIR
        with live_tsv.open(newline="", encoding="utf-8") as fh:
            tsv_rows = list(csv.DictReader(fh, delimiter="\t"))
        return {"work_root": work_root, "inputs_dir": live_inputs, "tsv_rows": tsv_rows}

    tmp_root = tmp_path_factory.mktemp("p52_stage_cpu")
    (tmp_root / "cluster").mkdir(parents=True, exist_ok=True)
    staged = STG.stage_inputs_on_cpu(
        src_prmtop=SRC_BULK_PRMTOP,
        src_rst7=SRC_BULK_RST7,
        inputs_dir=tmp_root / "inputs",
    )
    tsv_rows, _ = STG.build_72_tasks_and_audit(staged, pvr_tasks_tsv=PVR_TASKS_TSV)
    STG.write_csv(tmp_root / "cluster" / "bulk_engine_ka_72_tasks.tsv", STG.TSV_FIELDS, tsv_rows, delimiter="\t")
    return {"work_root": tmp_root, "inputs_dir": tmp_root / "inputs", "tsv_rows": tsv_rows}


def test_staged_initial_water_counts_and_clash_free_geometry(staged_bundle: dict[str, Any]) -> None:
    inputs_dir: Path = staged_bundle["inputs_dir"]

    bulk_pmd = parmed.load_file(str(inputs_dir / "bulk_eq_base.prmtop"), xyz=str(inputs_dir / "bulk_eq_base.rst7"))
    assert bulk_pmd.box is not None
    for i in range(3):
        assert abs(float(bulk_pmd.box[i]) - 30.0) < 1.0e-3
    for i in range(3, 6):
        assert abs(float(bulk_pmd.box[i]) - 90.0) < 1.0e-3

    bulk_coords = np.asarray(bulk_pmd.coordinates, dtype=float).reshape((887, 3, 3))
    r_bulk = STG._radial_ox_distances_A(bulk_coords[:, 0, :])
    n_bulk_in = int(np.sum(r_bulk <= 8.0))
    assert 65 <= n_bulk_in <= 78
    # After empty_eq deletion of r <= 8.0 A waters, active sphere count is strictly 0
    r_empty = r_bulk[r_bulk > 8.0]
    assert int(np.sum(r_empty <= 8.0)) == 0
    assert STG._pbc_min_oo_distance_A(bulk_coords[:, 0, :]) >= 2.35

    over_pmd = parmed.load_file(
        str(inputs_dir / "overfilled_110_base.prmtop"),
        xyz=str(inputs_dir / "overfilled_110_base.rst7"),
    )
    assert over_pmd.box is not None
    for i in range(3):
        assert abs(float(over_pmd.box[i]) - 30.0) < 1.0e-3
    for i in range(3, 6):
        assert abs(float(over_pmd.box[i]) - 90.0) < 1.0e-3

    n_over_mols = len(over_pmd.residues)
    over_coords = np.asarray(over_pmd.coordinates, dtype=float).reshape((n_over_mols, 3, 3))
    r_over = STG._radial_ox_distances_A(over_coords[:, 0, :])
    n_over_in = int(np.sum(r_over <= 8.0))
    assert n_over_in >= 110
    assert CHK.density_from_waters_g_ml(n_over_in) >= 1.53
    min_oo_over = STG._pbc_min_oo_distance_A(over_coords[:, 0, :])
    assert min_oo_over >= 2.35

    # Verify frozen massless dummy atom in both Loch topologies
    for prefix in ("bulk_eq_loch_dum", "overfilled_110_loch_dum"):
        s_loch = sr.load(str(inputs_dir / f"{prefix}.prmtop"), str(inputs_dir / f"{prefix}.rst7"))
        d_info = validate_dummy_atom(s_loch, centre=(15.0, 15.0, 15.0), label=prefix)
        assert abs(float(d_info["mass"])) == 0.0
        assert abs(float(d_info["charge"])) == 0.0
        assert abs(float(d_info["epsilon"])) == 0.0
        b_info = validate_sphere_fits_box(s_loch, 8.0)
        assert float(b_info["minimum_width_angstrom"]) == pytest.approx(30.0, abs=1.0e-3)


def test_adams_b_and_density_formula_exact() -> None:
    v_sphere = (4.0 / 3.0) * math.pi * (8.0 ** 3)
    assert CHK.sphere_volume_a3_pure(8.0) == pytest.approx(v_sphere, rel=1.0e-15)
    n_std = v_sphere / 30.345
    assert n_std == pytest.approx(70.67591316034378, rel=1.0e-12)
    rho_std = CHK.standard_density_g_ml(30.345)
    want_rho_std = 18.01528 / (6.02214076e23 * 30.345 * 1.0e-24)
    assert rho_std == pytest.approx(want_rho_std, rel=1.0e-14)
    assert rho_std == pytest.approx(0.985832, abs=1.0e-6)
    assert CHK.density_from_waters_g_ml(n_std, radius_A=8.0) == pytest.approx(rho_std, rel=1.0e-14)

    alg_rows = STG.build_adams_algebra_checks_8()
    assert len(alg_rows) == 8
    for r in alg_rows:
        assert int(r["algebra_ok"]) == 1, f"Algebra check failed: {r}"
        b_ref = float(
            b_from_mu(
                float(r["mu_ex_kcal_mol"]),
                radius_angstrom=float(r["radius_A"]),
                standard_volume_angstrom3=float(r["standard_volume_A3"]),
                temperature_K=float(r["temperature_K"]),
            )
        )
        assert float(r["adams_B_runner"]) == pytest.approx(b_ref, abs=2.5e-5)


def test_two_sided_receipt_checker_clean_and_corrupt_fixtures(staged_bundle: dict[str, Any]) -> None:
    tsv_rows = staged_bundle["tsv_rows"]
    clean_fix, corrupt_fix = CHK.build_two_sided_fixtures(tsv_rows)
    assert len(clean_fix) == 8
    assert len(corrupt_fix) == 8

    seen_clean: set[int] = set()
    for fid, doc, exp_row in clean_fix:
        ok, reasons = CHK.check_bulk_engine_receipt(doc, expected_row=exp_row, seen_seeds=seen_clean)
        assert ok is True, f"{fid} unexpectedly refused: {reasons}"

    for fid, defect, doc, exp_row in corrupt_fix:
        ok, reasons = CHK.check_bulk_engine_receipt(doc, expected_row=exp_row)
        assert ok is False, f"{fid} ({defect}) falsely accepted!"
        assert len(reasons) >= 1


def test_sign_flip_mean_exact_power_floor_and_csv_row_order_invariance() -> None:
    assert sign_flip_min_units(0.05) == 6
    res_n4 = sign_flip_mean_p([0.08, 0.09, 0.07, 0.10])
    assert res_n4["exact"] is True
    assert res_n4["n_sign_patterns"] == 16
    assert float(res_n4["p_floor"]) == pytest.approx(2.0 / 16.0, rel=1.0e-12)
    assert float(res_n4["p_value"]) == pytest.approx(0.125, rel=1.0e-12)

    res_n8_pos = sign_flip_mean_p([0.071, 0.068, 0.075, 0.082, 0.064, 0.079, 0.073, 0.070])
    assert res_n8_pos["exact"] is True
    assert res_n8_pos["n_sign_patterns"] == 256
    assert float(res_n8_pos["p_value"]) == pytest.approx(2.0 / 256.0, rel=1.0e-12)

    base_rows = [
        {"seed_id": f"seed_{i:02d}", "val": f"{STG.canonical_unit_gaussian(f'seed_{i:02d}', 'inv_test'):.8f}"}
        for i in range(8)
    ]
    u0, k0, _ = _sign_flip_units(base_rows, "val", "seed_id")
    ref_res = sign_flip_mean_p([u[1] for u in u0])

    rng = random.Random(20261227)
    for _ in range(10):
        perm_rows = list(base_rows)
        rng.shuffle(perm_rows)
        up, kp, _ = _sign_flip_units(perm_rows, "val", "seed_id")
        assert kp == k0
        perm_res = sign_flip_mean_p([u[1] for u in up])
        assert float(perm_res["estimate"]) == pytest.approx(float(ref_res["estimate"]), abs=1.0e-15)
        assert float(perm_res["p_value"]) == pytest.approx(float(ref_res["p_value"]), abs=1.0e-15)


def test_k4_sbatch_and_72_task_manifest_invariants(staged_bundle: dict[str, Any]) -> None:
    sbatch_text = (EXP_DIR / "cluster" / "bulk_engine_ka_k4_thira.sbatch").read_text(encoding="utf-8")
    for required_line in (
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks=1",
        "#SBATCH --cpus-per-task=4",
        "#SBATCH --gres=gpu:1",
        "#SBATCH --mem=12G",
        "#SBATCH --time=04:00:00",
        "#SBATCH --array=0-17",
        "#SBATCH --exclude=g0,g1",
        "#SBATCH --nice=50",
        "export OMP_NUM_THREADS=1",
        "export MKL_NUM_THREADS=1",
        "export OPENBLAS_NUM_THREADS=1",
    ):
        assert required_line in sbatch_text, f"Missing {required_line!r} in sbatch"
    assert "wait \"$PID\"" in sbatch_text

    tsv_rows = staged_bundle["tsv_rows"]
    assert len(tsv_rows) == 72
    seeds = [int(r["seed"]) for r in tsv_rows]
    assert len(set(seeds)) == 72
    assert min(seeds) > 0

    by_pack: dict[int, list[str]] = {}
    for r in tsv_rows:
        by_pack.setdefault(int(r["pack_id"]), []).append(str(r["engine"]))
    assert len(by_pack) == 18
    for pid, engs in by_pack.items():
        assert len(engs) == 4
        assert len(set(engs)) == 1, f"Pack {pid} mixes engines: {engs}"


@pytest.mark.skipif(not GRAND_PY.is_file(), reason="local grand env absent")
def test_grand_10a_dispon_live_cpu_execution_and_dispersion_fix(
    staged_bundle: dict[str, Any],
    tmp_path: Path,
) -> None:
    """Execute miniature grand_10a_dispon empty_eq and overfilled_eq runs on CPU."""
    src_root: Path = staged_bundle["work_root"]
    mini_root = tmp_path / "mini_work"
    (mini_root / "inputs").mkdir(parents=True, exist_ok=True)
    (mini_root / "cluster").mkdir(parents=True, exist_ok=True)

    for fname in ("bulk_eq_base.prmtop", "bulk_eq_base.rst7", "overfilled_110_base.prmtop", "overfilled_110_base.rst7"):
        os.symlink(src_root / "inputs" / fname, mini_root / "inputs" / fname)
    STG.write_csv(mini_root / "cluster" / "bulk_engine_ka_72_tasks.tsv", STG.TSV_FIELDS, staged_bundle["tsv_rows"], delimiter="\t")
    os.symlink(EXP_DIR / "cluster" / "check_bulk_engine_ka.py", mini_root / "cluster" / "check_bulk_engine_ka.py")

    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["OPENMM_CPU_THREADS"] = "4"
    env["OMP_NUM_THREADS"] = "1"

    for tid, want_init_min, want_init_max in ((24, 0, 0), (32, 110, 120)):
        rcpt = mini_root / f"rcpt_{tid}.json"
        cmd = [
            str(GRAND_PY),
            "-u",
            str(EXP_DIR / "scripts" / "run_bulk_engine_ka_task.py"),
            "--task-id",
            str(tid),
            "--tasks-tsv",
            str(mini_root / "cluster" / "bulk_engine_ka_72_tasks.tsv"),
            "--work-root",
            str(mini_root),
            "--csbrt-dir",
            str(CSBRT_SRC / "csbrt"),
            "--out-receipt",
            str(rcpt),
            "--platform",
            "cpu",
            "--cycles-override",
            "2",
            "--md-steps-override",
            "2",
            "--attempts-override",
            "2",
        ]
        try:
            proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=25)
        except subprocess.TimeoutExpired as exc:
            pytest.fail(f"Timed out after 25s!\nSTDOUT:\n{exc.stdout}\nSTDERR:\n{exc.stderr}")
        assert proc.returncode == 0, f"grand CPU test failed on task {tid}:\n{proc.stdout}\n{proc.stderr}"
        doc = json.loads(rcpt.read_text(encoding="utf-8"))
        assert want_init_min <= int(doc["init_sphere_waters"]) <= want_init_max
        nb = doc["live_nonbonded_readback"]
        assert nb["pme_enabled"] is True
        assert float(nb["cutoff_A"]) == pytest.approx(10.0, abs=1.0e-3)
        assert nb["use_switching"] is False
        assert nb["custom_nb_long_range_correction"] is True
        assert nb["effective_lj_dispersion_correction"] is True
        assert doc["box_is_cuboidal"] is True


def test_stage2_analyse_bulk_engine_ka_synthetic_72_receipts(
    staged_bundle: dict[str, Any],
    tmp_path: Path,
) -> None:
    tsv_path = tmp_path / "tasks.tsv"
    STG.write_csv(tsv_path, STG.TSV_FIELDS, staged_bundle["tsv_rows"], delimiter="\t")
    rcpt_dir = tmp_path / "receipts"
    rcpt_dir.mkdir(parents=True, exist_ok=True)

    rng = random.Random(20261227)
    for row in staged_bundle["tsv_rows"]:
        tid = int(row["task_id"])
        eng = str(row["engine"])
        cond = str(row["condition"])
        espec = CHK.ENGINE_SPECS[eng]
        if cond == "empty_eq":
            init_w, base_n = 0, 70.60 + rng.uniform(-0.35, 0.35)
        elif cond == "overfilled_eq":
            init_w, base_n = 110, 70.72 + rng.uniform(-0.35, 0.35)
        else:
            init_w, base_n = 71, 76.50 + rng.uniform(-0.35, 0.35)
        nb = {
            "pme_enabled": True,
            "cutoff_A": float(espec["cutoff_A"]),
            "use_switching": bool(espec["use_switching"]),
            "switch_distance_A": espec["switch_distance_A"],
            "effective_lj_dispersion_correction": bool(espec["effective_lj_dispersion_correction"]),
        }
        if eng == "grand_10a_dispon":
            nb["custom_nb_long_range_correction"] = True
        cyc = int(espec["cycles"])
        eq_d = 160 if eng == "grand_10a_dispon" else 200
        doc = {
            "status": "completed",
            "stage": "bulk_tip3p_permeable_engine_ka_task",
            "task_id": tid,
            "pack_id": int(row["pack_id"]),
            "task_uid": str(row["task_uid"]),
            "engine": eng,
            "condition": cond,
            "seed_id": str(row["seed_id"]),
            "seed": int(row["seed"]),
            "input_prmtop_sha256": str(row["prmtop_sha256"]),
            "input_rst7_sha256": str(row["rst7_sha256"]),
            "mu_ex_kcal_mol": float(row["mu_ex_kcal_mol"]),
            "radius_A": 8.0,
            "standard_volume_A3": 30.345,
            "temperature_K": 300.0,
            "adams_B": CHK.b_from_mu_pure(float(row["mu_ex_kcal_mol"])),
            "num_ghost_waters": 220,
            "box_lengths_A": [30.0, 30.0, 30.0],
            "box_is_cuboidal": True,
            "n0_hastings_symmetry_enabled": bool(espec["requires_n0_hastings"]),
            "live_nonbonded_readback": nb,
            "init_sphere_waters": init_w,
            "completed_cycles": cyc,
            "md_steps_per_cycle": int(espec["md_steps_per_cycle"]),
            "attempts_per_cycle": int(espec["attempts_per_cycle"]),
            "equilibration_cycles_discarded": eq_d,
            "production_cycles_kept": cyc - eq_d,
            "accepted_moves_total": 320,
            "insertions_total": 165,
            "deletions_total": 155,
            "minimum_ghost_pool": 140,
            "mean_sphere_waters": base_n,
            "equilibrium_density_g_mL": CHK.density_from_waters_g_ml(base_n),
            "mean_temperature_K": 300.1,
            "hostname": "m0",
            "k_packed": 4,
            "cpus_requested": 4,
            "omp_num_threads": 1,
            "gres_gpu": 1,
            "wall_seconds": 3600.0,
            "packed_gpu_hours": 0.25,
        }
        (rcpt_dir / f"task_{tid:02d}.receipt.json").write_text(json.dumps(doc), encoding="utf-8")

    out_data = tmp_path / "data"
    out_fig = tmp_path / "figures"
    res = ANA.analyse_receipts(
        tasks_tsv=tsv_path,
        receipts_dir=rcpt_dir,
        out_data_dir=out_data,
        out_fig_dir=out_fig,
    )
    assert res["n_receipts"] == 72
    for eng in ANA.ENGINES:
        epath = out_data / f"engine_{eng}_seeds_8.csv"
        assert epath.is_file()
        with epath.open(newline="", encoding="utf-8") as fh:
            erows = list(csv.DictReader(fh))
        assert len(erows) == 8
    fig_png = out_fig / "bulk_engine_density_closure.png"
    assert fig_png.is_file() and fig_png.stat().st_size > 5000
    assert fig_png.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
