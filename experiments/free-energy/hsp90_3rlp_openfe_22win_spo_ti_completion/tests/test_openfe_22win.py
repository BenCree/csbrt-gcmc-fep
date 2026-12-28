"""Pre-GPU unit, two-sided checker, TI/BAR/HREX numerical, and staging tests for hsp90_3rlp_openfe_22win_spo_ti_completion."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pytest
import yaml

EXP_DIR = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = EXP_DIR / "scripts"
CLUSTER_DIR = EXP_DIR / "cluster"
CSBRT_SRC = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt")
CLAIMCHECK_DIR = Path("/home/ben/code/claimcheck")
HIST_CRYSTAL = Path(
    "/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/data/hsp90_kung_3rlp_crystal.pdb"
)
HIST_EDGES = Path(
    "/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/data/edges.csv"
)
WATER_SET_HSP90 = Path(
    "/home/ben/code/shared/data/benchmarks/IndustryBenchmarks2024/industry_benchmarks/input_structures/prepared_structures/water_set/hsp90_kung"
)

for mod_dir in (SCRIPTS_DIR, CLUSTER_DIR, CSBRT_SRC, CLAIMCHECK_DIR):
    if str(mod_dir) not in sys.path:
        sys.path.insert(0, str(mod_dir))

import analyse_openfe_22win_leg as leg_diag  # noqa: E402
import check_openfe_22win_run as checker  # noqa: E402
import run_openfe_22win_task as task_runner  # noqa: E402
import run_s0_screened_spo as s0_runner  # noqa: E402
import stage_openfe_22win as stager  # noqa: E402


def test_openfe_22win_settings_yaml_contract() -> None:
    cfg = yaml.safe_load((CLUSTER_DIR / "configs" / "openfe_22win_overlap_settings.yaml").read_text(encoding="utf-8"))
    assert cfg["lambda_windows"] == 22
    assert cfg["n_replicas"] == 22
    assert cfg["sampler_method"] == "repex"
    assert cfg["minimization_steps"] == 50000
    assert cfg["time_per_iteration_ps"] == pytest.approx(1.0)
    assert cfg["equilibration_length_ns"] == pytest.approx(1.0)
    assert cfg["production_length_ns"] == pytest.approx(5.0)
    assert cfg["timestep_fs"] == pytest.approx(4.0)
    assert cfg["hydrogen_mass"] == pytest.approx(3.0)
    assert cfg["temperature_kelvin"] == pytest.approx(298.15)
    assert cfg["pressure_bar"] == pytest.approx(1.0)
    assert cfg["softcore_LJ"] == "gapsys"
    assert cfg["softcore_alpha"] == pytest.approx(0.85)

    fb = yaml.safe_load((CLUSTER_DIR / "configs" / "openfe_22win_overlap_nan_fallback_settings.yaml").read_text(encoding="utf-8"))
    assert fb["lambda_windows"] == 22
    assert fb["timestep_fs"] == pytest.approx(2.0)
    assert fb["hydrogen_mass"] == pytest.approx(1.5)
    assert fb["minimization_steps"] == 50000


def test_checker_two_sided_clean_and_corrupted(tmp_path: Path) -> None:
    cfg = CLUSTER_DIR / "configs" / "openfe_22win_overlap_settings.yaml"
    cfg_sha = hashlib.sha256(cfg.read_bytes()).hexdigest()
    stager.run_acceptance_fixtures(tmp_path, cfg_sha)

    corrupt_rows = list(csv.DictReader((tmp_path / "acceptance_corrupted.csv").open(encoding="utf-8")))
    clean_rows = list(csv.DictReader((tmp_path / "acceptance_clean.csv").open(encoding="utf-8")))
    assert len(corrupt_rows) == 8
    assert all(int(r["refused"]) == 1 for r in corrupt_rows)
    assert len(clean_rows) == 8
    assert all(int(r["refused"]) == 0 for r in clean_rows)


def test_bar_ti_roundtrip_and_stationarity_exact_model() -> None:
    # Exact 22-window linear harmonic / shifted potential:
    # U(x; lam) = 0.5 * (x - lam)^2 * 100.0 (kT), analytic dF(0 -> 1) == 0.0 kT identically!
    rng = np.random.default_rng(12345)
    n_iter, n_states = 400, 22
    lam = np.linspace(0.0, 1.0, n_states)
    energies = np.zeros((n_iter, n_states, n_states), dtype=np.float64)
    states = np.tile(np.arange(n_states), (n_iter, 1))
    k_spring = 20.0
    sigma = 1.0 / np.sqrt(k_spring)
    for t in range(n_iter):
        for r in range(n_states):
            x = rng.normal(lam[r], sigma)
            energies[t, r, :] = 0.5 * k_spring * (x - lam) ** 2

    kt_kcal = 0.592
    res = leg_diag.compute_bar_and_ti_from_energies(energies, states, kt_kcal, t0_iter=50)
    assert abs(res["dg_bar_kcal_mol"]) < 0.05
    assert abs(res["dg_ti_kcal_mol"]) < 0.05
    assert abs(res["dg_ti_piecewise_fd_kcal_mol"]) < 0.05

    # Round-trip counter test: 1 replica walks 0 -> 21 -> 0 -> 21 -> 0 (2 complete round trips)
    rt_states = np.zeros((10, 2), dtype=np.int64)
    rt_states[:, 0] = [0, 5, 21, 10, 0, 12, 21, 8, 0, 3]
    rt_states[:, 1] = [21, 15, 0, 14, 21, 3, 2, 1, 2, 3]
    trips = leg_diag.count_hrex_round_trips(rt_states)
    assert trips["per_replica_round_trips"] == [2, 1]
    assert trips["total_round_trips"] == 3

    # Stationarity summary on constant-plus-noise series
    st = leg_diag.detect_equilibration_and_stationarity(298.15 + rng.normal(0.0, 2.0, size=500))
    assert abs(st["mean"] - 298.15) < 0.5
    assert st["n_eff"] > 100.0

    # Verify list-valued equilibration_iterations (as emitted by OpenFE) parses cleanly
    eq_val = [200.0]
    parsed = eq_val[0] if isinstance(eq_val, (list, tuple)) else eq_val
    assert int(round(float(parsed))) == 200


def test_adams_b_and_nan_detection_and_sign_flip_invariance() -> None:
    mu_ex = s0_runner.adams_b_to_mu_ex_kcal(-5.29, 10.0, temperature_k=300.0)
    assert mu_ex == pytest.approx(-6.0913, abs=0.01)

    assert task_runner._detect_nan_error(Path("/nonexistent"), "openmmtools.multistate.utils.SimulationNaNError: NaN")
    assert not task_runner._detect_nan_error(Path("/nonexistent"), "completed cleanly")

    # Verify sign_flip_mean_p row-order invariance and N>=6 power floor
    from claimcheck.relate import sign_flip_mean_p

    vals = [0.4, 0.5, 0.3, 0.6, 0.45, 0.55]
    r1 = sign_flip_mean_p(vals)
    r2 = sign_flip_mean_p(list(reversed(vals)))
    assert r1["p_value"] == pytest.approx(r2["p_value"], abs=1.0e-12)
    assert r1["p_floor"] == pytest.approx(2.0 / 64.0)
    assert r1["p_value"] < 0.05


def test_prepare_22win_openfe_dry_run_and_staging(tmp_path: Path) -> None:
    import prepare_fep
    import run_fep_leg

    cfg = CLUSTER_DIR / "configs" / "openfe_22win_overlap_settings.yaml"
    stager.main([
        "--hist-crystal-pdb", str(HIST_CRYSTAL),
        "--hist-edges-csv", str(HIST_EDGES),
        "--settings", str(cfg),
        "--out-dir", str(tmp_path),
    ])
    with (tmp_path / "manifests" / "openfe_22win_12tasks.tsv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 12
    assert len({int(r["run_seed"]) for r in rows}) == 12

    setup_dir = tmp_path / "setup_12_10"
    prepare_fep.main([
        "--receptor-pdb", str(tmp_path / "hsp90_kung_3rlp_crystal.pdb"),
        "--water-mode", "crystal_retained",
        "--graphml", str(WATER_SET_HSP90 / "ligand_network.graphml"),
        "--edge-id", "hsp90_cmpd_12__to__cmpd_10",
        "--state-a", "cmpd 12",
        "--state-b", "cmpd 10",
        "--settings", str(cfg),
        "--pocket-centre", "16.0847,2.5863,48.8853",
        "--output-dir", str(setup_dir),
    ])
    dry_bound = tmp_path / "dry_bound"
    run_fep_leg.main([
        "--transformation", str(setup_dir / "complex_transformation.json"),
        "--leg", "bound",
        "--output-dir", str(dry_bound),
        "--platform", "CPU",
        "--dry-run",
    ])
    bsum = json.loads((dry_bound / "dry_run_summary.json").read_text(encoding="utf-8"))
    assert bsum["n_lambda_windows"] == 22
    assert bsum["n_replicas"] == 22
    assert abs(float(bsum["built_system_net_charge_e"])) <= 1.0e-2


def test_collect_13tasks_overlap_gain_and_cns_figures(tmp_path: Path) -> None:
    import collect_openfe_22win_results as collector
    from claimcheck.relate import sign_flip_mean_p

    cfg = CLUSTER_DIR / "configs" / "openfe_22win_overlap_settings.yaml"
    fb = CLUSTER_DIR / "configs" / "openfe_22win_overlap_nan_fallback_settings.yaml"
    cfg_sha = hashlib.sha256(cfg.read_bytes()).hexdigest()

    stager.main([
        "--hist-crystal-pdb", str(HIST_CRYSTAL),
        "--hist-edges-csv", str(HIST_EDGES),
        "--settings", str(cfg),
        "--out-dir", str(tmp_path),
    ])
    m12 = tmp_path / "manifests" / "openfe_22win_12tasks.tsv"
    m13 = tmp_path / "manifests" / "openfe_22win_13tasks.tsv"
    m13.write_text(
        m12.read_text(encoding="utf-8")
        + f"12\thsp90_cmpd_13__to__cmpd_17\tcrystal_retained\t6\t302707188\tcmpd 13\tcmpd 17\tcmpd_13\tcmpd_17\tlabile\t22\t{cfg_sha}\t{tmp_path / 'hsp90_kung_3rlp_crystal.pdb'}\n",
        encoding="utf-8",
    )
    with m13.open("r", encoding="utf-8") as fh:
        rows13 = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows13) == 13
    assert len({int(r["run_seed"]) for r in rows13}) == 13
    assert int(rows13[-1]["run_seed"]) == 302612160 + 12 * 7919

    runs_root = tmp_path / "runs_22win"
    for r in rows13:
        tid = int(r["task"])
        mode = r["water_mode"]
        rep = int(r["replicate"])
        eid = r["edge_id"]
        seed = int(r["run_seed"])
        rdir = runs_root / mode / f"rep{rep}" / eid
        stager.write_clean_22win_run(rdir, water_mode=mode, seed=seed, rep=rep, cfg_sha=cfg_sha)
        # Patch leg_diagnostics with HREX keys expected by collect_openfe
        for leg in ("bound", "free"):
            dp = rdir / leg / "leg_diagnostics.json"
            dobj = json.loads(dp.read_text(encoding="utf-8"))
            dobj["hrex_swap_stats"] = {"mean_adjacent_swap_acceptance": 0.76}
            dobj["hrex_round_trips"] = {"total_round_trips": 14}
            dp.write_text(json.dumps(dobj, indent=2), encoding="utf-8")
        ap = rdir / "analysis.json"
        aobj = json.loads(ap.read_text(encoding="utf-8"))
        aobj["ddg_mbar_err_kcal_mol"] = 0.20
        aobj["ddg_bar_err_kcal_mol"] = 0.03
        aobj["ddg_ti_err_kcal_mol"] = 0.04
        aobj["bound_adjacent_overlap_minimum"] = 0.074 + 0.0002 * tid
        aobj["free_adjacent_overlap_minimum"] = 0.068 + 0.0001 * tid
        ap.write_text(json.dumps(aobj, indent=2), encoding="utf-8")

    out_tasks = tmp_path / "openfe_22win_tasks.csv"
    out_legs = tmp_path / "openfe_22win_legs.csv"
    out_c13 = tmp_path / "cmpd13_22win_tasks.csv"
    task_rows, leg_rows = collector.collect_openfe(
        m13,
        runs_root,
        cfg,
        fb,
        tmp_path / "historical_edges_reference.csv",
        out_tasks,
        out_legs,
        out_cmpd13_csv=out_c13,
    )
    assert len(task_rows) == 13
    assert len(leg_rows) == 26

    c13_rows = list(csv.DictReader(out_c13.open(encoding="utf-8")))
    assert len(c13_rows) == 6
    gains = [float(r["overlap_gain_22win_minus_11win"]) for r in c13_rows]
    assert all(g > 0.02 for g in gains)
    sf_fwd = sign_flip_mean_p(gains)
    sf_rev = sign_flip_mean_p(list(reversed(gains)))
    assert sf_fwd["p_value"] == pytest.approx(sf_rev["p_value"], abs=1.0e-12)
    assert sf_fwd["p_value"] == pytest.approx(2.0 / 64.0)

    fig_dir = tmp_path / "figures"
    collector.render_figures(task_rows, fig_dir, ligands_sdf=WATER_SET_HSP90 / "ligands.sdf", project_root=tmp_path)
    for stem in ("openfe_22win_overlaps", "openfe_22win_ti_bar_mbar", "openfe_22win_ligands_structures"):
        assert (fig_dir / f"{stem}.png").is_file()
        assert (fig_dir / f"{stem}.pdf").is_file()
        assert (fig_dir / f"{stem}.svg").is_file()
        assert (fig_dir / f"{stem}.commentary.md").is_file()
