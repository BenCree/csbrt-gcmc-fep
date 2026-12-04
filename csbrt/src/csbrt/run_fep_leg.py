#!/usr/bin/env python3
"""Run or resume one OpenFE RelativeHybridTopologyProtocol leg and publish a verified checkpoint."""

from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import sys
from typing import Any

import numpy as np

from pipeline_utils import (
    checkpoint_matches,
    complete_checkpoint,
    implementation_signature,
    read_json,
    require_file,
    sha256,
    validate_recorded_outputs,
    write_json_atomic,
)
from seeding import verify_seed_ledger


SEED_LEDGER = "seed_ledger.jsonl"
DEFAULT_SEED_SHIM_DIR = Path(__file__).resolve().parent / "seed_shim"
PLATFORM_MAP = {
    "cuda": "CUDA",
    "opencl": "OpenCL",
    "cpu": "CPU",
}


def options(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--transformation", type=Path, required=True)
    parser.add_argument("--leg", choices=("bound", "free"), required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help="Base random seed for OpenMM contexts and host RNG (1 to 2147483647).",
    )
    parser.add_argument(
        "--seed-shim",
        type=Path,
        default=None,
        help="Optional directory holding sitecustomize.py (defaults to csbrt's seed_shim).",
    )
    parser.add_argument(
        "--platform",
        default=None,
        choices=("CUDA", "OpenCL", "CPU", "cuda", "opencl", "cpu"),
        help="Override OpenMM compute platform in the transformation protocol settings.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate Transformation and build HybridTopologySetupUnit without MD sampling.",
    )
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--_execute-worker", action="store_true", help=argparse.SUPPRESS)
    return parser.parse_args(argv)


def _normalize_platform(raw: str | None) -> str | None:
    if raw is None:
        return None
    return PLATFORM_MAP[raw.strip().lower()]


def _load_transformation(path: Path, *, platform_override: str | None = None):
    import gufe
    from openfe.protocols.openmm_rfe import RelativeHybridTopologyProtocol

    tx = gufe.Transformation.from_json(file=require_file(path))
    if platform_override is not None:
        updated_settings = tx.protocol.settings.unfrozen_copy()
        updated_settings.engine_settings.compute_platform = platform_override
        tx = gufe.Transformation(
            stateA=tx.stateA,
            stateB=tx.stateB,
            mapping=tx.mapping,
            protocol=RelativeHybridTopologyProtocol(settings=updated_settings),
            name=tx.name,
        )
    return tx


def _adjacent_overlaps(matrix: Any) -> list[float]:
    array = np.asarray(matrix, dtype=float)
    if array.ndim != 2 or array.shape[0] != array.shape[1] or array.shape[0] < 2:
        return []
    return [
        float(min(array[idx, idx + 1], array[idx + 1, idx]))
        for idx in range(array.shape[0] - 1)
    ]


def _serialise(value: Any) -> Any:
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.integer, np.floating)):
        return value.item()
    if isinstance(value, (str, int, bool)) or value is None:
        return value
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict):
        return {str(k): _serialise(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_serialise(v) for v in value]
    if hasattr(value, "m") and hasattr(value, "u"):
        return str(value)
    if isinstance(value, Path):
        return str(value)
    return str(value)


def _inspect_hybrid_system(system: Any) -> dict[str, Any]:
    """Read back particle count and lambda=0 NonbondedForce net charge (e)."""
    import openmm
    import openmm.unit as omm_unit

    n_particles = int(system.getNumParticles())
    nb_forces = [
        system.getForce(idx)
        for idx in range(system.getNumForces())
        if isinstance(system.getForce(idx), openmm.NonbondedForce)
    ]
    if len(nb_forces) != 1:
        raise ValueError(f"Expected 1 NonbondedForce in hybrid system; found {len(nb_forces)}")
    nb = nb_forces[0]
    net_charge = 0.0
    for pid in range(nb.getNumParticles()):
        q, _, _ = nb.getParticleParameters(pid)
        net_charge += float(q.value_in_unit(omm_unit.elementary_charge))
    return {
        "n_particles": n_particles,
        "built_system_net_charge_e": net_charge,
    }


def _find_hybrid_system_file(dag_result: Any, shared_dir: Path) -> Path:
    for pu_res in dag_result.protocol_unit_results:
        sys_val = pu_res.outputs.get("system") if isinstance(pu_res.outputs, dict) else None
        if sys_val is not None:
            candidate = Path(sys_val)
            if candidate.is_file():
                return candidate
    matches = sorted(shared_dir.rglob("hybrid_system.xml.bz2"))
    if not matches:
        raise FileNotFoundError(f"hybrid_system.xml.bz2 not found under {shared_dir}")
    return matches[0]


def _run_dry(transformation: Any, leg: str, output: Path) -> None:
    """Validate Transformation, run setup unit in dry mode, and write summary JSON."""
    from openfe.protocols.openmm_rfe.hybridtop_units import HybridTopologySetupUnit

    transformation.protocol.validate(
        stateA=transformation.stateA,
        stateB=transformation.stateB,
        mapping=transformation.mapping,
    )
    dag = transformation.create()
    setup_units = [u for u in dag.protocol_units if isinstance(u, HybridTopologySetupUnit)]
    if not setup_units:
        raise RuntimeError("Transformation DAG contains no HybridTopologySetupUnit")
    dry_shared = output / "dry_shared"
    dry_scratch = output / "dry_scratch"
    dry_shared.mkdir(parents=True, exist_ok=True)
    dry_scratch.mkdir(parents=True, exist_ok=True)
    setup_out = setup_units[0].run(
        dry=True,
        verbose=True,
        scratch_basepath=dry_scratch,
        shared_basepath=dry_shared,
    )
    sys_stats = _inspect_hybrid_system(setup_out["hybrid_system"])
    payload = {
        "status": "dry_run",
        "leg": leg,
        "transformation_name": transformation.name,
        "n_lambda_windows": int(transformation.protocol.settings.lambda_settings.lambda_windows),
        "n_replicas": int(transformation.protocol.settings.simulation_settings.n_replicas),
        "sampler_method": str(transformation.protocol.settings.simulation_settings.sampler_method),
        "compute_platform": str(transformation.protocol.settings.engine_settings.compute_platform),
        **sys_stats,
    }
    write_json_atomic(output / "dry_run_summary.json", payload)
    print(json.dumps(payload, indent=2), flush=True)


def _execute_worker(opt: argparse.Namespace) -> None:
    """Execute one OpenFE ProtocolDAG in a clean subprocess (with optional seed shim)."""
    from gufe.protocols import execute_DAG
    from openff.units import unit as offunit
    from openfe.protocols.openmm_utils.serialization import deserialize

    platform_override = _normalize_platform(opt.platform)
    tx = _load_transformation(opt.transformation, platform_override=platform_override)
    tx.protocol.validate(stateA=tx.stateA, stateB=tx.stateB, mapping=tx.mapping)

    output = opt.output_dir.resolve()
    shared_dir = output / "shared"
    scratch_dir = output / "scratch"
    shared_dir.mkdir(parents=True, exist_ok=True)
    scratch_dir.mkdir(parents=True, exist_ok=True)

    dag = tx.create()
    dag_result = execute_DAG(
        dag,
        shared_basedir=shared_dir,
        scratch_basedir=scratch_dir,
        keep_shared=True,
        raise_error=True,
        n_retries=0,
    )
    dag_result_path = output / "dag_result.json"
    dag_result.to_json(dag_result_path)

    protocol_result = tx.protocol.gather([dag_result])
    estimate = float(protocol_result.get_estimate().to(offunit.kilocalorie_per_mole).m)
    indiv = protocol_result.get_individual_estimates()
    mbar_errs = [
        float(err.to(offunit.kilocalorie_per_mole).m)
        for _, err in indiv
    ]
    unit_err = (
        mbar_errs[0]
        if len(mbar_errs) == 1
        else max(
            float(protocol_result.get_uncertainty().to(offunit.kilocalorie_per_mole).m),
            float(np.sqrt(np.mean(np.square(mbar_errs)))) if mbar_errs else 0.0,
        )
    )

    overlap_dicts = protocol_result.get_overlap_matrices()
    overlap_matrices = [np.asarray(ov["matrix"], dtype=float) for ov in overlap_dicts]
    adj_overlaps = [ov for mat in overlap_matrices for ov in _adjacent_overlaps(mat)]
    min_adj_overlap = float(min(adj_overlaps)) if adj_overlaps else None

    try:
        repex_stats = _serialise(protocol_result.get_replica_transition_statistics())
    except ValueError:
        repex_stats = None

    system_path = _find_hybrid_system_file(dag_result, shared_dir)
    hybrid_system = deserialize(system_path)
    sys_stats = _inspect_hybrid_system(hybrid_system)

    result_payload = {
        "status": "completed",
        "leg": opt.leg,
        "transformation_name": tx.name,
        "sampler_method": str(tx.protocol.settings.simulation_settings.sampler_method),
        "compute_platform": str(tx.protocol.settings.engine_settings.compute_platform),
        "n_lambda_windows": int(tx.protocol.settings.lambda_settings.lambda_windows),
        "n_replicas": int(tx.protocol.settings.simulation_settings.n_replicas),
        "protocol_repeats": int(tx.protocol.settings.protocol_repeats),
        "unit_estimate_kcal_mol": estimate,
        "unit_estimate_error_kcal_mol": unit_err,
        "mbar_bootstrap_errors_kcal_mol": mbar_errs,
        "repeat_uncertainty_kcal_mol": float(
            protocol_result.get_uncertainty().to(offunit.kilocalorie_per_mole).m
        ),
        "overlap_matrices": _serialise(overlap_dicts),
        "min_adjacent_overlap": min_adj_overlap,
        "replica_exchange_statistics": repex_stats,
        "equilibration_iterations": _serialise(protocol_result.equilibration_iterations()),
        "production_iterations": _serialise(protocol_result.production_iterations()),
        "hybrid_system_path": str(system_path),
        **sys_stats,
    }
    write_json_atomic(output / "result.json", result_payload)


def main(argv: list[str] | None = None) -> None:
    opt = options(argv)
    if opt._execute_worker:
        _execute_worker(opt)
        return

    tx_path = require_file(opt.transformation)
    platform_override = _normalize_platform(opt.platform)
    output = opt.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)

    if opt.dry_run:
        tx = _load_transformation(tx_path, platform_override=platform_override)
        _run_dry(tx, opt.leg, output)
        return

    if opt.seed is None and opt.seed_shim is not None:
        raise ValueError("--seed-shim requires --seed")
    shim_file = None
    if opt.seed is not None:
        if not 1 <= opt.seed <= 2147483647:
            raise ValueError("--seed must be in 1..2147483647; 0 means unseeded in OpenMM")
        shim_dir = opt.seed_shim.resolve() if opt.seed_shim is not None else DEFAULT_SEED_SHIM_DIR
        shim_file = require_file(shim_dir / "sitecustomize.py")

    tx_payload = json.loads(require_file(tx_path).read_text(encoding="utf-8"))
    if not isinstance(tx_payload, (dict, list)) or not tx_payload:
        raise ValueError(f"Expected a non-empty JSON object or gufe keyed list in {tx_path}")
    tx_sha = sha256(tx_path)
    del tx_payload

    marker = output / "fep_leg.complete.json"
    result_path = output / "result.json"
    dag_result_path = output / "dag_result.json"
    log_path = output / "runner.stdout.log"

    signature: dict[str, Any] = {
        "leg": opt.leg,
        "transformation_sha256": tx_sha,
        "platform": platform_override,
        "implementation": implementation_signature(
            sources={
                "run_fep_leg.py": Path(__file__),
                "pipeline_utils.py": Path(__file__).with_name("pipeline_utils.py"),
                "seeding.py": Path(__file__).with_name("seeding.py"),
            },
            distributions=("openfe", "gufe", "openmm", "openmmtools", "pymbar"),
            modules=("openfe", "gufe", "openmm", "openmmtools"),
        ),
    }
    if opt.seed is not None:
        assert shim_file is not None
        signature["seed"] = opt.seed
        signature["seed_shim_sha256"] = sha256(shim_file)

    expected_outputs = [log_path, result_path, dag_result_path]
    if opt.seed is not None:
        expected_outputs.append(output / SEED_LEDGER)

    if not opt.force and checkpoint_matches(
        marker, signature=signature, outputs=expected_outputs
    ):
        validate_recorded_outputs(marker)
        print(f"FEP leg checkpoint is valid: {marker}", flush=True)
        return
    marker.unlink(missing_ok=True)
    if opt.seed is not None:
        (output / SEED_LEDGER).unlink(missing_ok=True)

    worker_cmd = [
        sys.executable,
        "-u",
        str(Path(__file__).resolve()),
        "--transformation",
        str(tx_path),
        "--leg",
        opt.leg,
        "--output-dir",
        str(output),
        "--_execute-worker",
    ]
    if platform_override is not None:
        worker_cmd.extend(["--platform", platform_override])

    environment = os.environ.copy()
    environment["PYMBAR_DISABLE_JAX"] = "1"
    if platform_override == "CUDA" and not environment.get("CUDA_VISIBLE_DEVICES"):
        environment["CUDA_VISIBLE_DEVICES"] = "0"
    if opt.seed is not None:
        assert shim_file is not None
        shim_dir_str = str(shim_file.parent)
        existing = environment.get("PYTHONPATH")
        environment["PYTHONPATH"] = shim_dir_str + (os.pathsep + existing if existing else "")
        environment["FEP_SEED"] = str(opt.seed)
        environment["FEP_SEED_LEG"] = opt.leg
        environment["FEP_SEED_LEDGER"] = str(output / SEED_LEDGER)

    with log_path.open("a") as handle:
        handle.write(f"[pipeline] command: {shlex.join(worker_cmd)}\n")
        if opt.seed is not None:
            handle.write(f"[pipeline] seed: {opt.seed} leg={opt.leg} shim={shim_file}\n")
        handle.flush()
        subprocess.run(
            worker_cmd,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=True,
            text=True,
            env=environment,
        )

    res = read_json(result_path)
    require_file(dag_result_path)
    net_charge = float(res["built_system_net_charge_e"])
    if not math.isclose(net_charge, 0.0, abs_tol=1.0e-2):
        raise RuntimeError(
            f"Built hybrid system net charge at lambda=0 is {net_charge:.6f} e (expected neutral)"
        )

    n_windows = int(res["n_lambda_windows"])
    outputs = [log_path, result_path, dag_result_path]
    details: dict[str, Any] = {
        "leg": opt.leg,
        "transformation": str(tx_path),
        "transformation_sha256": tx_sha,
        "n_lambda_windows": n_windows,
        "n_particles": int(res["n_particles"]),
        "built_system_net_charge_e": net_charge,
        "unit_estimate_kcal_mol": float(res["unit_estimate_kcal_mol"]),
        "unit_estimate_error_kcal_mol": float(res["unit_estimate_error_kcal_mol"]),
        "min_adjacent_overlap": res.get("min_adjacent_overlap"),
    }
    if opt.seed is not None:
        ledger_path = output / SEED_LEDGER
        details["seed"] = opt.seed
        details["seed_ledger"] = verify_seed_ledger(
            ledger_path, expected_windows=n_windows, multiplexed_contexts=True
        )
        outputs.append(ledger_path)

    complete_checkpoint(
        marker,
        signature=signature,
        outputs=outputs,
        details=details,
    )
    print(f"FEP_LEG_COMPLETE={marker}", flush=True)


if __name__ == "__main__":
    main()
