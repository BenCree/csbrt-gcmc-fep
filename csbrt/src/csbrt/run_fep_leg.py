#!/usr/bin/env python3
"""Run or resume one SOMD2 FEP leg and publish a verified completion marker."""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess

import yaml

from pipeline_utils import (
    complete_checkpoint,
    implementation_signature,
    require_file,
    sha256,
    validate_recorded_outputs,
)
from seeding import verify_seed_ledger


SEED_LEDGER = "seed_ledger.jsonl"
DEFAULT_SEED_SHIM_DIR = Path(__file__).resolve().parent / "seed_shim"


def options() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stream", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--leg", choices=("bound", "free"), required=True)
    parser.add_argument("--platform", default="cuda", choices=("cuda", "opencl"))
    parser.add_argument("--max-gpus", type=int, default=1)
    parser.add_argument("--gcmc-bound", action="store_true")
    parser.add_argument("--gcmc-selection", default="resname LIG")
    parser.add_argument("--gcmc-radius", default="10 A")
    parser.add_argument("--gcmc-num-waters", type=int, default=45)
    parser.add_argument("--gcmc-frequency", default=None)
    parser.add_argument("--gcmc-num-attempts", type=int, default=None)
    parser.add_argument("--gcmc-standard-volume", default="30.345 A^3")
    parser.add_argument("--gcmc-excess-chemical-potential", default="-6.09 kcal/mol")
    parser.add_argument("--gcmc-bulk-sampling-probability", type=float, default=0.0)
    parser.add_argument(
        "--allow-ring-breaking",
        action="store_true",
        help="Apply ring-breaking numerical stability overrides to the SOMD2 config "
        "(timestep 2 fs, hmr false, h_mass_factor 1.0, perturbable_constraint none, "
        "equilibration_timestep 1 fs, equilibration_constraints false, and doubled "
        "equilibration_time with at least 100 ps).",
    )
    parser.add_argument(
        "--replica-exchange",
        action="store_true",
        help="Enable Hamiltonian replica exchange, overriding the config. Swaps "
        "configurations between neighbouring lambda windows, which raises "
        "adjacent-window overlap directly. Measured overhead is negligible "
        "(SOMD2 keeps all replicas resident on the GPU rather than swapping "
        "contexts in and out), but two costs are real: GPU memory scales with "
        "num_lambda (SOMD2 logs its estimate before starting -- check it fits), "
        "and mixing work scales as num_lambda^2 per cycle, where cycles = "
        "runtime / energy_frequency. Raise energy_frequency for REX runs.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help="Base random seed for every OpenMM context of this leg (1 to 2147483647).",
    )
    parser.add_argument(
        "--seed-shim",
        type=Path,
        default=None,
        help="Optional directory holding sitecustomize.py (defaults to csbrt's built-in seed_shim).",
    )
    return parser.parse_args()


def somd2_failure_hints(output: Path) -> str:
    """Extract the real SOMD2 error lines from the leg logs, so a zero-Parquet
    failure reports its cause (PTX/CUDA mismatch, minimisation blow-up, missing
    nvcc, OOM, ...) instead of an opaque 'found 0'."""
    import re

    patterns = re.compile(
        r"CUDA_ERROR|UNSUPPORTED_PTX|PTX version|minimis|equilibrat.*fail|"
        r"NaN|not finite|unstable|Error running|Exception|Traceback|"
        r"out of memory|CUDA out|requires nvcc|no kernel image|RuntimeError",
        re.IGNORECASE,
    )
    seen: list[str] = []
    for name in ("log.txt", "runner.stdout.log"):
        path = output / name
        if not path.is_file():
            continue
        for line in path.read_text(errors="replace").splitlines():
            stripped = line.strip()
            if stripped and patterns.search(stripped) and stripped not in seen:
                seen.append(stripped)
    return "\n".join(seen[-15:])


def _double_ps(raw: object, *, min_ps: float = 100.0) -> str:
    """Return doubled equilibration duration in ps (or min_ps when smaller/absent)."""
    if raw is None:
        return f"{int(min_ps)} ps"
    text = str(raw).strip().lower()
    parts = text.split()
    try:
        val = float(parts[0])
    except (IndexError, ValueError):
        return f"{int(min_ps)} ps"
    unit_name = parts[1] if len(parts) > 1 else "ps"
    if unit_name.startswith("ns"):
        ps = val * 1000.0
    elif unit_name.startswith("fs"):
        ps = val / 1000.0
    else:
        ps = val
    doubled = max(min_ps, 2.0 * ps)
    return f"{int(doubled) if doubled.is_integer() else doubled} ps"


def apply_ring_breaking_defaults(config_payload: dict[str, object]) -> dict[str, object]:
    """Return an updated SOMD2 config mapping tuned for ring-breaking edges."""
    if not isinstance(config_payload, dict):
        raise ValueError("SOMD2 configuration must be a YAML mapping")
    updated = dict(config_payload)
    updated["timestep"] = "2 fs"
    updated["hmr"] = False
    updated["h_mass_factor"] = 1.0
    updated["perturbable_constraint"] = "none"
    updated["equilibration_timestep"] = "1 fs"
    updated["equilibration_constraints"] = False
    updated["equilibration_time"] = _double_ps(updated.get("equilibration_time"), min_ps=100.0)
    return updated


def resume_mode(output: Path, expected_windows: int) -> str | None:
    """Decide how SOMD2 should treat whatever is already in `output`.

    SOMD2 restarts each lambda window from its own checkpoint file and raises
    FileNotFoundError for any that is missing, so a *partial* checkpoint set is not
    resumable -- passing --restart against one kills the entire leg.

    That is not hypothetical. On 2026-07-31 a cancelled array left a single
    checkpoint_0.00000.npz behind; the resubmit eight seconds later found it, passed
    --restart, and every window from lambda=0.1 upwards died immediately on a
    checkpoint that had never been written. Fifty-two tasks burned nine minutes each
    and produced nothing, with no error naming the cause.

    So --restart requires a checkpoint for every window. An incomplete set is stale
    state from a killed run: delete it and rebuild. The SOMD2 checkpoint extension is
    version-dependent (.s3 on older releases, .npz on 2026.1); matching only one would
    silently fall through and discard completed windows.
    """
    checkpoints = [
        path
        for pattern in ("checkpoint_*.s3", "checkpoint_*.npz")
        for path in output.glob(pattern)
    ]
    if len(checkpoints) >= expected_windows > 0:
        return "--restart"
    if checkpoints:
        stale = sorted(path.name for path in checkpoints)
        print(
            f"[pipeline] {len(checkpoints)} of {expected_windows} checkpoints present "
            f"in {output}; SOMD2 cannot restart from a partial set, so this leg will be "
            f"rebuilt. Discarding stale checkpoints: {', '.join(stale[:4])}"
            f"{' ...' if len(stale) > 4 else ''}",
            flush=True,
        )
        for path in checkpoints:
            path.unlink()
        return "--overwrite"
    if list(output.glob("config*.yaml")):
        # A prior launch can fail before the first checkpoint (for example at CUDA
        # kernel compilation). SOMD2 otherwise refuses its own stale config/topology
        # files, so rebuild only this uncheckpointed attempt.
        return "--overwrite"
    return None


def main() -> None:
    opt = options()
    stream = require_file(opt.stream)
    config = require_file(opt.config)
    config_payload = yaml.safe_load(config.read_text())
    if not isinstance(config_payload, dict):
        raise ValueError("SOMD2 configuration must be a YAML mapping")
    lambda_values = config_payload.get("lambda_values")
    if lambda_values is not None:
        if not isinstance(lambda_values, list) or len(lambda_values) < 2:
            raise ValueError("lambda_values must contain at least two windows")
        expected_windows = len(lambda_values)
    else:
        expected_windows = int(config_payload.get("num_lambda", 11))
        if expected_windows < 2:
            raise ValueError("num_lambda must be at least two")
    if opt.max_gpus < 1:
        raise ValueError("--max-gpus must be positive")
    if opt.gcmc_bound and opt.leg != "bound":
        raise ValueError("GCMC is only enabled for the bound leg")
    if opt.gcmc_num_waters < 1 or not 0 <= opt.gcmc_bulk_sampling_probability <= 1:
        raise ValueError("Invalid GCMC water count or bulk-sampling probability")
    if opt.gcmc_num_attempts is not None and opt.gcmc_num_attempts < 1:
        raise ValueError("--gcmc-num-attempts must be positive")
    if opt.seed is None and opt.seed_shim is not None:
        raise ValueError("--seed-shim requires --seed")
    shim_file = None
    if opt.seed is not None:
        if not 1 <= opt.seed <= 2147483647:
            raise ValueError("--seed must be in 1..2147483647; 0 means unseeded in OpenMM")
        shim_dir = opt.seed_shim.resolve() if opt.seed_shim is not None else DEFAULT_SEED_SHIM_DIR
        shim_file = require_file(shim_dir / "sitecustomize.py")
    somd2 = shutil.which("somd2")
    if somd2 is None:
        raise FileNotFoundError(
            "somd2 is not active; create/activate the separate Mamba FEP environment"
        )

    output = opt.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)

    # --replica-exchange and --allow-ring-breaking override the config. Write the
    # amended config beside the leg so what actually ran is recorded cleanly.
    config_overridden = False
    if opt.allow_ring_breaking:
        config_payload = apply_ring_breaking_defaults(config_payload)
        config_overridden = True
    if opt.replica_exchange and not config_payload.get("replica_exchange"):
        config_payload["replica_exchange"] = True
        config_overridden = True
    if config_overridden:
        effective = output / "effective_config.yaml"
        effective.write_text(yaml.safe_dump(config_payload, sort_keys=True))
        config = effective
        print(f"config overrides enabled; effective config written to {effective}",
              flush=True)

    marker = output / "fep_leg.complete.json"
    signature = {
        "leg": opt.leg,
        "stream_sha256": sha256(stream),
        "config_sha256": sha256(config),
        "platform": opt.platform,
        "max_gpus": opt.max_gpus,
        "gcmc": opt.gcmc_bound,
        "gcmc_selection": opt.gcmc_selection if opt.gcmc_bound else None,
        "gcmc_radius": opt.gcmc_radius if opt.gcmc_bound else None,
        "gcmc_num_waters": opt.gcmc_num_waters if opt.gcmc_bound else None,
        "gcmc_standard_volume": opt.gcmc_standard_volume if opt.gcmc_bound else None,
        "gcmc_excess_chemical_potential": (
            opt.gcmc_excess_chemical_potential if opt.gcmc_bound else None
        ),
        "gcmc_bulk_sampling_probability": (
            opt.gcmc_bulk_sampling_probability if opt.gcmc_bound else None
        ),
        "allow_ring_breaking": bool(opt.allow_ring_breaking),
        "implementation": implementation_signature(
            sources={
                "run_fep_leg.py": Path(__file__),
                "pipeline_utils.py": Path(__file__).with_name("pipeline_utils.py"),
                "seeding.py": Path(__file__).with_name("seeding.py"),
            },
            distributions=("somd2", "sire"),
            modules=("somd2", "sire"),
        ),
    }
    if opt.gcmc_bound and opt.gcmc_frequency is not None:
        signature["gcmc_frequency"] = opt.gcmc_frequency
    if opt.gcmc_bound and opt.gcmc_num_attempts is not None:
        signature["gcmc_num_attempts"] = opt.gcmc_num_attempts
    if opt.seed is not None:
        assert shim_file is not None
        signature["seed"] = opt.seed
        signature["seed_shim_sha256"] = sha256(shim_file)
    if marker.is_file():
        payload = json.loads(marker.read_text())
        if (
            payload.get("status") == "completed"
            and payload.get("signature") == signature
        ):
            validate_recorded_outputs(marker)
            print(f"FEP leg checkpoint is valid: {marker}", flush=True)
            return
        marker.unlink()

    command = [
        somd2,
        str(stream),
        "--config", str(config),
        "--output-directory", str(output),
        "--platform", opt.platform,
        "--max-gpus", str(opt.max_gpus),
    ]
    # SOMD2 checkpoint extension is version-dependent (.s3 on older releases,
    # .npz on 2026.1). Matching only one silently falls through to --overwrite,
    # which discards every completed lambda window and re-runs the whole leg.
    resume_flag = resume_mode(output, expected_windows)
    if resume_flag:
        command.append(resume_flag)
    if opt.gcmc_bound:
        command.extend(
            [
                "--gcmc",
                "--gcmc-selection", opt.gcmc_selection,
                "--gcmc-radius", opt.gcmc_radius,
                "--gcmc-num-waters", str(opt.gcmc_num_waters),
                "--gcmc-standard-volume", opt.gcmc_standard_volume,
                "--gcmc-excess-chemical-potential", opt.gcmc_excess_chemical_potential,
                "--gcmc-bulk-sampling-probability", str(opt.gcmc_bulk_sampling_probability),
            ]
        )
        if opt.gcmc_frequency is not None:
            command.extend(["--gcmc-frequency", str(opt.gcmc_frequency)])
        if opt.gcmc_num_attempts is not None:
            command.extend(["--gcmc-num-attempts", str(opt.gcmc_num_attempts)])
    log = output / "runner.stdout.log"
    with log.open("a") as handle:
        handle.write(f"[pipeline] command: {shlex.join(command)}\n")
        handle.flush()
        environment = os.environ.copy()
        if opt.platform == "cuda" and not environment.get("CUDA_VISIBLE_DEVICES"):
            # Slurm normally sets this. Make a one-GPU local invocation behave
            # the same way without overriding scheduler-assigned devices.
            environment["CUDA_VISIBLE_DEVICES"] = "0"
        if opt.seed is not None:
            assert shim_file is not None
            shim_dir = str(shim_file.parent)
            existing = environment.get("PYTHONPATH")
            environment["PYTHONPATH"] = shim_dir + (os.pathsep + existing if existing else "")
            environment["FEP_SEED"] = str(opt.seed)
            environment["FEP_SEED_LEG"] = opt.leg
            environment["FEP_SEED_LEDGER"] = str(output / SEED_LEDGER)
            handle.write(f"[pipeline] seed: {opt.seed} leg={opt.leg} shim={shim_file}\n")
            handle.flush()
        subprocess.run(
            command,
            stdout=handle,
            stderr=subprocess.STDOUT,
            check=True,
            text=True,
            env=environment,
        )

    energies = sorted(output.glob("energy_traj_*.parquet"))
    if len(energies) != expected_windows:
        hints = somd2_failure_hints(output)
        detail = (
            f"\nSOMD2 reported (from {output}/log.txt):\n{hints}"
            if hints
            else f"\nNo error lines matched; inspect {output}/log.txt and "
            f"{output}/runner.stdout.log directly."
        )
        raise RuntimeError(
            f"Expected {expected_windows} lambda energy trajectories, found "
            f"{len(energies)} - SOMD2 wrote no/partial energies for this leg.{detail}"
        )
    outputs = [log, *energies]
    details = {
        "leg": opt.leg,
        "stream": str(stream),
        "stream_sha256": sha256(stream),
        "config": str(config),
        "config_sha256": sha256(config),
        "lambda_energy_files": len(energies),
        "expected_lambda_windows": expected_windows,
    }
    if opt.seed is not None:
        ledger = output / SEED_LEDGER
        details["seed"] = opt.seed
        details["seed_ledger"] = verify_seed_ledger(ledger, expected_windows)
        outputs.append(ledger)
    complete_checkpoint(
        marker,
        signature=signature,
        outputs=outputs,
        details=details,
    )
    print(f"FEP_LEG_COMPLETE={marker}", flush=True)


if __name__ == "__main__":
    main()
