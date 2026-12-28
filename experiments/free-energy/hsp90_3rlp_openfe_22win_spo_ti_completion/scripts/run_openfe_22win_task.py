#!/usr/bin/env python3
"""Execute one 22-window OpenFE RelativeHybridTopologyProtocol task with fail-soft NaN retry and post-leg TI/BAR/MBAR + E/P/T/V/density diagnostics."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import time
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
EXP_DIR = SCRIPT_DIR.parent
CLUSTER_DIR = EXP_DIR / "cluster"
for mod_dir in (SCRIPT_DIR, CLUSTER_DIR):
    if str(mod_dir) not in sys.path:
        sys.path.insert(0, str(mod_dir))

import analyse_openfe_22win_leg as leg_diag  # noqa: E402
import check_openfe_22win_run as checker  # noqa: E402

POCKET_CENTRE = "16.0847,2.5863,48.8853"
EXPERIMENT_NAME = "hsp90_3rlp_openfe_22win_spo_ti_completion"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _detect_nan_error(log_path: Path, output_text: str = "") -> bool:
    hay = output_text
    if log_path.is_file():
        hay += "\n" + log_path.read_text(encoding="utf-8", errors="replace")[-16384:]
    return "SimulationNaNError" in hay or "Potential energy is NaN" in hay or "IntegratorMoveError" in hay


def _run_subprocess(cmd: list[str], *, env: dict[str, str], log_path: Path | None = None) -> subprocess.CompletedProcess[str]:
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
    if log_path is not None:
        with log_path.open("a", encoding="utf-8") as fh:
            if proc.stdout:
                fh.write(proc.stdout)
            if proc.stderr:
                fh.write(proc.stderr)
    return proc


def _prepare_and_run_leg(
    *,
    python_bin: str,
    csbrt_src: Path,
    shim_dir: Path,
    receptor_pdb: Path,
    graphml: Path,
    edge_id: str,
    state_a: str,
    state_b: str,
    water_mode: str,
    settings_yaml: Path,
    fallback_yaml: Path | None,
    bound_prmtop: Path | None,
    bound_rst7: Path | None,
    run_dir: Path,
    leg: str,
    seed: int,
    platform: str,
    temperature_k: float,
    pressure_bar: float,
    allow_fallback: bool,
    smoke: bool,
    env_base: dict[str, str],
) -> dict[str, Any]:
    """Run one leg (bound/free), retrying once with fallback YAML ONLY if SimulationNaNError occurs."""
    leg_dir = run_dir / leg
    setup_dir = run_dir / "setup"
    tx_name = "complex_transformation.json" if leg == "bound" else "solvent_transformation.json"
    used_fallback = False
    active_yaml = settings_yaml

    for attempt in range(2):
        if attempt == 1:
            if not allow_fallback or fallback_yaml is None:
                raise RuntimeError(f"{leg} leg failed with SimulationNaNError and no fallback allowed")
            used_fallback = True
            active_yaml = fallback_yaml
            # Re-prepare transformations under fallback YAML in setup_fallback so primary setup stays intact if needed
            setup_dir = run_dir / "setup_nan_fallback"
            if leg_dir.exists():
                shutil.rmtree(leg_dir)
            leg_dir.mkdir(parents=True, exist_ok=True)
            prep_cmd = [
                python_bin,
                "-u",
                str(csbrt_src / "prepare_fep.py"),
                "--receptor-pdb", str(receptor_pdb),
                "--water-mode", water_mode,
                "--graphml", str(graphml),
                "--edge-id", edge_id,
                "--state-a", state_a,
                "--state-b", state_b,
                "--settings", str(active_yaml),
                "--pocket-centre", POCKET_CENTRE,
                "--output-dir", str(setup_dir),
            ]
            if water_mode == "gcmc_seeded":
                assert bound_prmtop is not None and bound_rst7 is not None
                prep_cmd.extend(["--bound-prmtop", str(bound_prmtop), "--bound-rst7", str(bound_rst7)])
            p_res = _run_subprocess(prep_cmd, env=env_base, log_path=run_dir / "wrapper.log")
            if p_res.returncode != 0:
                raise RuntimeError(f"Fallback prepare_fep failed: {p_res.stderr}")

        leg_dir.mkdir(parents=True, exist_ok=True)
        leg_env = dict(env_base)
        leg_env["OPENFE_THERMO_CSV"] = str(leg_dir / "thermo_state_timeseries.csv")
        leg_env["OPENFE_PRESSURE_STRIDE"] = "25"

        cmd = [
            python_bin,
            "-u",
            str(csbrt_src / "run_fep_leg.py"),
            "--transformation", str(setup_dir / tx_name),
            "--leg", leg,
            "--output-dir", str(leg_dir),
            "--seed", str(seed),
            "--seed-shim", str(shim_dir),
            "--platform", platform,
        ]
        proc = _run_subprocess(cmd, env=leg_env, log_path=run_dir / "wrapper.log")
        if proc.returncode == 0:
            diag = leg_diag.analyse_leg(leg_dir, temperature_k=temperature_k, pressure_bar=pressure_bar, smoke=smoke)
            return {
                "leg": leg,
                "used_nan_fallback": used_fallback,
                "settings_yaml": str(active_yaml),
                "settings_sha256": sha256_file(active_yaml),
                "diagnostics": diag,
            }
        runner_log = leg_dir / "runner.stdout.log"
        if attempt == 0 and allow_fallback and fallback_yaml is not None and _detect_nan_error(runner_log, proc.stdout + proc.stderr):
            with (run_dir / "wrapper.log").open("a", encoding="utf-8") as fh:
                fh.write(f"[{leg}] SimulationNaNError detected at 4.0 fs; retrying with fallback 2.0 fs / 1.5 amu\n")
            continue
        raise RuntimeError(f"{leg} leg failed (rc={proc.returncode}): see {runner_log}")

    raise RuntimeError("Unreachable")


def run_task(
    *,
    task_row: dict[str, str],
    run_dir: Path,
    receptor_pdb: Path,
    graphml: Path,
    settings_yaml: Path,
    fallback_yaml: Path | None,
    csbrt_src: Path,
    shim_dir: Path,
    python_bin: str,
    s0_prod_dir: Path | None,
    platform: str = "CUDA",
    smoke: bool = False,
) -> dict[str, Any]:
    t0 = time.monotonic()
    run_dir = run_dir.resolve()
    run_dir.mkdir(parents=True, exist_ok=True)

    task_id = int(task_row["task"])
    edge_id = task_row["edge_id"]
    water_mode = task_row["water_mode"]
    replicate = int(task_row["replicate"])
    run_seed = int(task_row["run_seed"])
    state_a = task_row["ligand_a"]
    state_b = task_row["ligand_b"]
    slug_a = task_row["state_a"]

    bound_prmtop: Path | None = None
    bound_rst7: Path | None = None
    bound_rst7_sha: str | None = None
    if water_mode == "gcmc_seeded":
        if s0_prod_dir is None:
            raise ValueError("--s0-prod-dir required for gcmc_seeded")
        bound_prmtop = s0_prod_dir / f"hsp90_{slug_a}-final.prmtop"
        bound_rst7 = s0_prod_dir / f"hsp90_{slug_a}-final.rst7"
        if not (bound_prmtop.is_file() and bound_rst7.is_file()):
            raise FileNotFoundError(f"Missing screened SPO-GCMC handoff {bound_prmtop} / {bound_rst7}")
        bound_rst7_sha = sha256_file(bound_rst7)

    cfg_sha = sha256_file(settings_yaml)
    fb_sha = sha256_file(fallback_yaml) if fallback_yaml is not None else None

    if (run_dir / "analysis.json").is_file():
        probs, _ = checker.check_run(
            run_dir,
            expected_config_sha=cfg_sha,
            expected_fallback_sha=fb_sha,
            expected_water_mode=water_mode,
            expected_windows=22,
            smoke=smoke,
        )
        if not probs:
            return json.loads((run_dir / "analysis.json").read_text(encoding="utf-8"))

    receipt = {
        "experiment": EXPERIMENT_NAME,
        "task": task_id,
        "edge_id": edge_id,
        "water_mode": water_mode,
        "expected_windows": 22,
        "replicate": replicate,
        "run_seed": run_seed,
        "ligand_a": state_a,
        "ligand_b": state_b,
        "state_a": slug_a,
        "state_b": task_row["state_b"],
        "s0_prod_dir": str(s0_prod_dir) if s0_prod_dir else None,
        "bound_prmtop": str(bound_prmtop) if bound_prmtop else None,
        "bound_rst7": str(bound_rst7) if bound_rst7 else None,
        "bound_rst7_sha256": bound_rst7_sha,
        "config": str(settings_yaml),
        "config_sha256": cfg_sha,
        "fallback_config": str(fallback_yaml) if fallback_yaml else None,
        "fallback_config_sha256": fb_sha,
        "host": socket.gethostname(),
        "started": datetime.now(timezone.utc).isoformat(),
    }
    (run_dir / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")

    env_base = os.environ.copy()
    env_base["OMP_NUM_THREADS"] = "1"
    env_base["MKL_NUM_THREADS"] = "1"
    env_base["OPENBLAS_NUM_THREADS"] = "1"
    env_base["PYMBAR_DISABLE_JAX"] = "1"
    env_base["PYTHONPATH"] = f"{csbrt_src}{os.pathsep}{env_base.get('PYTHONPATH', '')}".rstrip(os.pathsep)

    prep_cmd = [
        python_bin,
        "-u",
        str(csbrt_src / "prepare_fep.py"),
        "--receptor-pdb", str(receptor_pdb),
        "--water-mode", water_mode,
        "--graphml", str(graphml),
        "--edge-id", edge_id,
        "--state-a", state_a,
        "--state-b", state_b,
        "--settings", str(settings_yaml),
        "--pocket-centre", POCKET_CENTRE,
        "--output-dir", str(run_dir / "setup"),
    ]
    if water_mode == "gcmc_seeded":
        assert bound_prmtop is not None and bound_rst7 is not None
        prep_cmd.extend(["--bound-prmtop", str(bound_prmtop), "--bound-rst7", str(bound_rst7)])
    p_res = _run_subprocess(prep_cmd, env=env_base, log_path=run_dir / "wrapper.log")
    if p_res.returncode != 0:
        raise RuntimeError(f"prepare_fep failed (rc={p_res.returncode}): {p_res.stderr}")

    bound_info = _prepare_and_run_leg(
        python_bin=python_bin,
        csbrt_src=csbrt_src,
        shim_dir=shim_dir,
        receptor_pdb=receptor_pdb,
        graphml=graphml,
        edge_id=edge_id,
        state_a=state_a,
        state_b=state_b,
        water_mode=water_mode,
        settings_yaml=settings_yaml,
        fallback_yaml=fallback_yaml,
        bound_prmtop=bound_prmtop,
        bound_rst7=bound_rst7,
        run_dir=run_dir,
        leg="bound",
        seed=run_seed,
        platform=platform,
        temperature_k=298.15,
        pressure_bar=1.0,
        allow_fallback=not smoke,
        smoke=smoke,
        env_base=env_base,
    )
    free_info = _prepare_and_run_leg(
        python_bin=python_bin,
        csbrt_src=csbrt_src,
        shim_dir=shim_dir,
        receptor_pdb=receptor_pdb,
        graphml=graphml,
        edge_id=edge_id,
        state_a=state_a,
        state_b=state_b,
        water_mode=water_mode,
        settings_yaml=settings_yaml,
        fallback_yaml=fallback_yaml,
        bound_prmtop=bound_prmtop,
        bound_rst7=bound_rst7,
        run_dir=run_dir,
        leg="free",
        seed=run_seed,
        platform=platform,
        temperature_k=298.15,
        pressure_bar=1.0,
        allow_fallback=not smoke,
        smoke=smoke,
        env_base=env_base,
    )

    ana_cmd = [
        python_bin,
        "-u",
        str(csbrt_src / "analyse_fep.py"),
        "--bound-output", str(run_dir / "bound"),
        "--free-output", str(run_dir / "free"),
        "--edge-id", edge_id,
        "--output", str(run_dir / "analysis.json"),
    ]
    a_res = _run_subprocess(ana_cmd, env=env_base, log_path=run_dir / "wrapper.log")
    if a_res.returncode != 0:
        raise RuntimeError(f"analyse_fep failed (rc={a_res.returncode}): {a_res.stderr}")

    analysis = json.loads((run_dir / "analysis.json").read_text(encoding="utf-8"))
    b_diag = bound_info["diagnostics"]
    f_diag = free_info["diagnostics"]
    ddg_mbar = float(b_diag["dg_mbar_kcal_mol"]) - float(f_diag["dg_mbar_kcal_mol"])
    err_mbar = math.hypot(float(b_diag["err_mbar_kcal_mol"]), float(f_diag["err_mbar_kcal_mol"]))
    if b_diag["dg_bar_kcal_mol"] is not None and f_diag["dg_bar_kcal_mol"] is not None:
        ddg_bar = float(b_diag["dg_bar_kcal_mol"]) - float(f_diag["dg_bar_kcal_mol"])
        err_bar = math.hypot(float(b_diag["err_bar_kcal_mol"]), float(f_diag["err_bar_kcal_mol"]))
    else:
        ddg_bar, err_bar = None, None
    if b_diag["dg_ti_kcal_mol"] is not None and f_diag["dg_ti_kcal_mol"] is not None:
        ddg_ti = float(b_diag["dg_ti_kcal_mol"]) - float(f_diag["dg_ti_kcal_mol"])
        err_ti = math.hypot(float(b_diag["err_ti_kcal_mol"]), float(f_diag["err_ti_kcal_mol"]))
        ddg_ti_pw = float(b_diag["dg_ti_piecewise_fd_kcal_mol"]) - float(f_diag["dg_ti_piecewise_fd_kcal_mol"])
    else:
        ddg_ti, err_ti, ddg_ti_pw = None, None, None

    analysis.update({
        "ddg_mbar_kcal_mol": ddg_mbar,
        "ddg_mbar_err_kcal_mol": err_mbar,
        "ddg_bar_kcal_mol": ddg_bar,
        "ddg_bar_err_kcal_mol": err_bar,
        "ddg_ti_kcal_mol": ddg_ti,
        "ddg_ti_err_kcal_mol": err_ti,
        "ddg_ti_piecewise_fd_kcal_mol": ddg_ti_pw,
        "bound_used_nan_fallback": bool(bound_info["used_nan_fallback"]),
        "free_used_nan_fallback": bool(free_info["used_nan_fallback"]),
        "wall_seconds": round(time.monotonic() - t0, 3),
        "host": socket.gethostname(),
    })
    (run_dir / "analysis.json").write_text(json.dumps(analysis, indent=2) + "\n", encoding="utf-8")

    probs, summ = checker.check_run(
        run_dir,
        expected_config_sha=cfg_sha,
        expected_fallback_sha=fb_sha,
        expected_water_mode=water_mode,
        expected_windows=22,
        smoke=smoke,
    )
    if probs:
        raise RuntimeError(f"Acceptance check failed for task {task_id}: {probs}")
    return summ


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--task-id", type=int, required=True)
    ap.add_argument("--work-root", type=Path, required=True)
    ap.add_argument("--receptor-pdb", type=Path, required=True)
    ap.add_argument("--graphml", type=Path, required=True)
    ap.add_argument("--settings", type=Path, required=True)
    ap.add_argument("--fallback-settings", type=Path, default=None)
    ap.add_argument("--csbrt-src", type=Path, required=True)
    ap.add_argument("--shim-dir", type=Path, default=SCRIPT_DIR / "openfe_thermo_shim")
    ap.add_argument("--python-bin", default=sys.executable)
    ap.add_argument("--s0-root", type=Path, default=None)
    ap.add_argument("--platform", default="CUDA")
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args(argv)

    import csv

    with args.manifest.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    match = [r for r in rows if int(r["task"]) == args.task_id]
    if not match:
        raise ValueError(f"Task {args.task_id} not found in {args.manifest}")
    row = match[0]
    run_dir = args.work_root / "runs_22win" / row["water_mode"] / f"rep{int(row['replicate'])}" / row["edge_id"]
    s0_prod_dir = (
        args.s0_root / f"rep{int(row['replicate'])}" / "prod"
        if row["water_mode"] == "gcmc_seeded" and args.s0_root is not None
        else None
    )
    summ = run_task(
        task_row=row,
        run_dir=run_dir,
        receptor_pdb=args.receptor_pdb,
        graphml=args.graphml,
        settings_yaml=args.settings,
        fallback_yaml=args.fallback_settings,
        csbrt_src=args.csbrt_src,
        shim_dir=args.shim_dir,
        python_bin=args.python_bin,
        s0_prod_dir=s0_prod_dir,
        platform=args.platform,
        smoke=args.smoke,
    )
    print(json.dumps(summ, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
