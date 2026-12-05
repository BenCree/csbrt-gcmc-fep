#!/usr/bin/env python3
"""Adjacent-B Hamiltonian/Metropolis replica exchange for Grand Canonical Integration.

Samples a sorted schedule of Adams values ``B_0 < B_1 < ... < B_{M-1}`` in
parallel with periodic alternating even/odd Metropolis swaps between adjacent
states. In the grand canonical ensemble at fixed temperature and GCMC sphere
volume, the unnormalised configuration weight at Adams value ``B_k`` is
``exp(-beta * U(X) + N * B_k)`` where ``U(X)`` is independent of ``B_k`` and
``N`` is the instantaneous active water count in the sphere. Swapping walkers at
states ``i`` (``B_i``, ``N_i``) and ``j`` (``B_j``, ``N_j``) has exact
Metropolis acceptance probability:

    p_acc = min(1.0, exp((N_i - N_j) * (B_j - B_i)))

Outputs follow the ``window_{k:02d}/{prefix}_titration.{csv,json}`` layout and
``gci_window.complete.json`` checksum markers so ``gci_analyse.py`` pools the
resulting titration curves without modification.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import math
import multiprocessing as mp
import os
from pathlib import Path
import time
from typing import Any, Callable, Sequence

import numpy as np

from pipeline_utils import (
    complete_checkpoint,
    finite_csv,
    implementation_signature,
    query_num_waters,
    sha256,
    write_json_atomic,
)


GCI_STANDARD_VOLUME_ANGSTROM3 = 30.345
GCI_MAX_ABS_B = 80.0
GCI_CYCLES = 625
GCI_ATTEMPTS = 400
GCI_MD_STEPS = 4_000
GCI_REPORT_INTERVAL = 500
GCI_SEED_OFFSET = 100
GCI_DUMMY_RESNAME = "DUM"
GCI_DUMMY_ATOMNAME = "SPH"
GCI_DUMMY_RESNUM = 9991
DEFAULT_BATCH_SIZE = 50
DEFAULT_SEED = 20260714
# Must match ev71_loch_common.TEMPERATURE_K (300.0 K) used by make_sampler/make_dynamics.
TEMPERATURE_K = 300.0
TIMESTEP_FS = 2.0
MU_HYDRATION_DEFAULT = -6.09

_query_num_waters = query_num_waters


@dataclass(frozen=True)
class StepObservation:
    """Per-walker observation returned after one MD + GCMC cycle."""

    walker_id: int
    sphere_waters: int
    ghost_pool: int
    delta_accepted_moves: int
    delta_accepted_attempts: int
    delta_insertions: int
    delta_deletions: int


def validate_b_schedule(b_values: Sequence[float]) -> list[float]:
    """Validate a strictly increasing finite Adams schedule within Loch float32 bounds."""
    values = [float(v) for v in b_values]
    if len(values) < 2:
        raise ValueError(f"Replica exchange requires at least 2 Adams states; got {len(values)}")
    for idx, val in enumerate(values):
        if not math.isfinite(val):
            raise ValueError(f"Adams value at index {idx} must be finite; got {val!r}")
        if abs(val) > GCI_MAX_ABS_B:
            raise ValueError(
                f"|B| = {abs(val):.6g} at index {idx} exceeds {GCI_MAX_ABS_B:g}; "
                "exp(+-B) would overflow or underflow inside Loch"
            )
    for idx in range(len(values) - 1):
        if not values[idx] < values[idx + 1]:
            raise ValueError(
                f"Adams schedule must be strictly increasing; found "
                f"B[{idx}]={values[idx]} >= B[{idx + 1}]={values[idx + 1]}"
            )
    return values


def resolve_b_schedule(
    *,
    b_values: Sequence[float] | None = None,
    b_min: float | None = None,
    b_max: float | None = None,
    num_windows: int | None = None,
) -> list[float]:
    """Resolve an explicit list or uniform grid of Adams values."""
    if b_values is not None:
        return validate_b_schedule(b_values)
    if b_min is None or b_max is None or num_windows is None:
        raise ValueError("Provide --b-values or all of --b-min, --b-max, and --num-windows")
    if int(num_windows) < 2:
        raise ValueError("--num-windows must be >= 2")
    grid = np.linspace(float(b_min), float(b_max), int(num_windows))
    return validate_b_schedule([float(x) for x in grid])


def _set_scalar_unit(existing: Any, value: float, unit_str: str) -> Any:
    """Update a Sire unit quantity or lightweight mock value holder cleanly."""
    if isinstance(existing, (int, float)):
        return float(value)
    mod_name = getattr(type(existing), "__module__", "")
    if not mod_name.startswith("sire"):
        if hasattr(existing, "value"):
            return type(existing)(float(value))
        return float(value)
    try:
        import loch  # noqa: F401, PLC0415  (ensures BioSimSpace mixed_api before sire.u)
    except ImportError:
        pass
    try:
        import sire as sr  # noqa: PLC0415

        return float(value) * sr.u(unit_str)
    except ImportError:
        pass
    return float(value)


def _read_scalar_value(obj: Any) -> float:
    if hasattr(obj, "value"):
        val = obj.value
        return float(val() if callable(val) else val)
    return float(obj)


def assert_loch_adams_matches(
    sampler: Any, expected_b: float, *, tolerance: float = 1.0e-9
) -> float:
    """Verify ``_exp_B``, ``_exp_minus_B``, ``_exp_B_bulk``, and ``_exp_minus_B_bulk``."""
    target = float(expected_b)
    exp_b = float(getattr(sampler, "_exp_B"))
    exp_minus_b = float(getattr(sampler, "_exp_minus_B"))
    if not exp_b > 0.0 or not math.isfinite(exp_b):
        raise RuntimeError(f"Loch stored invalid _exp_B = {exp_b!r}")
    if not exp_minus_b > 0.0 or not math.isfinite(exp_minus_b):
        raise RuntimeError(f"Loch stored invalid _exp_minus_B = {exp_minus_b!r}")
    actual = math.log(exp_b)
    actual_neg = -math.log(exp_minus_b)
    if abs(actual - target) > float(tolerance) or abs(actual_neg - target) > float(tolerance):
        raise RuntimeError(
            f"Loch Adams mismatch: requested B={target:.12g}, "
            f"log(_exp_B)={actual:.12g}, -log(_exp_minus_B)={actual_neg:.12g}"
        )

    radius = _read_scalar_value(getattr(sampler, "_radius"))
    box_vol = _read_scalar_value(getattr(sampler, "_space").volume())
    gcmc_vol = (4.0 * math.pi * radius**3) / 3.0
    expected_b_bulk = target + math.log(box_vol / gcmc_vol)
    exp_b_bulk = float(getattr(sampler, "_exp_B_bulk"))
    exp_minus_b_bulk = float(getattr(sampler, "_exp_minus_B_bulk"))
    if not exp_b_bulk > 0.0 or not exp_minus_b_bulk > 0.0:
        raise RuntimeError("Loch bulk Adams exponentials must be positive")
    if (
        abs(math.log(exp_b_bulk) - expected_b_bulk) > float(tolerance)
        or abs(-math.log(exp_minus_b_bulk) - expected_b_bulk) > float(tolerance)
    ):
        raise RuntimeError(
            f"Loch bulk Adams mismatch: expected B_bulk={expected_b_bulk:.12g}, "
            f"got {math.log(exp_b_bulk):.12g}"
        )
    return actual


def set_sampler_target_b(sampler: Any, target_b: float) -> float:
    """Update a Loch ``GCMCSampler``'s Adams value ``B`` and ``mu`` in-place and verify."""
    b_val = float(target_b)
    if not math.isfinite(b_val) or abs(b_val) > GCI_MAX_ABS_B:
        raise ValueError(f"Invalid target_b {target_b!r}")

    beta = float(getattr(sampler, "_beta"))
    adams_shift = float(getattr(sampler, "_adams_shift"))
    std_vol = _read_scalar_value(getattr(sampler, "_standard_volume"))
    radius = _read_scalar_value(getattr(sampler, "_radius"))
    box_vol = _read_scalar_value(getattr(sampler, "_space").volume())
    gcmc_vol = (4.0 * math.pi * radius**3) / 3.0

    mu_val = (b_val - adams_shift - math.log(gcmc_vol / std_vol)) / beta
    b_bulk = b_val + math.log(box_vol / gcmc_vol)

    sampler._excess_chemical_potential = _set_scalar_unit(
        getattr(sampler, "_excess_chemical_potential", None),
        mu_val,
        "kcal/mol",
    )
    sampler._exp_B = float(np.exp(b_val))
    sampler._exp_minus_B = float(np.exp(-b_val))
    sampler._exp_B_bulk = float(np.exp(b_bulk))
    sampler._exp_minus_B_bulk = float(np.exp(-b_bulk))
    return assert_loch_adams_matches(sampler, b_val)


def metropolis_swap_acceptance(
    n_i: int | float,
    n_j: int | float,
    b_i: float,
    b_j: float,
) -> float:
    """Return exact grand-canonical Metropolis swap probability between states ``i`` and ``j``."""
    delta = (float(n_i) - float(n_j)) * (float(b_j) - float(b_i))
    if delta >= 0.0:
        return 1.0
    if delta < -700.0:
        return 0.0
    return float(math.exp(delta))


def metropolis_swap_sweep(
    b_values: Sequence[float],
    state_to_walker: Sequence[int],
    walker_waters: Sequence[int],
    rng: np.random.Generator,
    parity: int,
    *,
    pair_attempts: list[int] | None = None,
    pair_accepts: list[int] | None = None,
) -> tuple[list[int], int]:
    """Perform one even (``parity=0``) or odd (``parity=1``) adjacent-pair swap sweep."""
    n_states = len(b_values)
    updated = list(state_to_walker)
    if len(updated) != n_states:
        raise ValueError("state_to_walker length must match b_values")
    if set(updated) != set(range(n_states)):
        raise ValueError("state_to_walker must be a bijection over 0..M-1")

    start = int(parity) % 2
    accepts = 0
    for i in range(start, n_states - 1, 2):
        j = i + 1
        wi = updated[i]
        wj = updated[j]
        if pair_attempts is not None:
            pair_attempts[i] += 1
        p_acc = metropolis_swap_acceptance(
            walker_waters[wi],
            walker_waters[wj],
            b_values[i],
            b_values[j],
        )
        if p_acc >= 1.0 or float(rng.random()) < p_acc:
            updated[i], updated[j] = wj, wi
            accepts += 1
            if pair_accepts is not None:
                pair_accepts[i] += 1
    return updated, accepts


def compute_round_trips(walker_state_history: Sequence[Sequence[int]], n_states: int) -> list[int]:
    """Count completed extreme-to-extreme round trips for each walker."""
    if n_states < 2:
        return [0 for _ in walker_state_history]
    last_state = n_states - 1
    counts: list[int] = []
    for history in walker_state_history:
        trips = 0
        origin: int | None = None
        extreme_hit: int | None = None
        for state in history:
            if state not in (0, last_state):
                continue
            if origin is None:
                origin = state
            elif extreme_hit is None and state != origin:
                extreme_hit = state
            elif extreme_hit is not None and state == origin:
                trips += 1
                extreme_hit = None
        counts.append(trips)
    return counts


class _StateTitrationCsv:
    """Write ``gci_analyse.py``-compatible per-state titration CSV with ``walker_id``."""

    COLUMNS = (
        "step",
        "cycle",
        "md_steps_completed",
        "sphere_waters",
        "accepted_moves",
        "accepted_attempts",
        "insertions",
        "deletions",
        "ghost_pool",
        "walker_id",
    )

    def __init__(self, path: Path):
        path.parent.mkdir(parents=True, exist_ok=True)
        self._handle = path.open("w", newline="", encoding="utf-8")
        import csv as _csv  # noqa: PLC0415

        self._writer = _csv.writer(self._handle, lineterminator="\n")
        self._writer.writerow(self.COLUMNS)
        self._handle.flush()

    def write(
        self,
        *,
        step: int,
        cycle: int,
        md_steps_completed: int,
        sphere_waters: int,
        accepted_moves: int,
        accepted_attempts: int,
        insertions: int,
        deletions: int,
        ghost_pool: int,
        walker_id: int,
    ) -> None:
        self._writer.writerow([
            int(step),
            int(cycle),
            int(md_steps_completed),
            int(sphere_waters),
            int(accepted_moves),
            int(accepted_attempts),
            int(insertions),
            int(deletions),
            int(ghost_pool),
            int(walker_id),
        ])
        self._handle.flush()

    def close(self) -> None:
        self._handle.close()


def _parse_devices(raw: str) -> list[str]:
    items = [part.strip() for part in str(raw).split(",") if part.strip()]
    if not items:
        raise ValueError("--devices must contain at least one device identifier")
    return items


def _worker_main(
    conn: Any,
    *,
    worker_id: int,
    device_id: str,
    worker_specs: list[dict[str, Any]],
) -> None:
    """Persistent GPU worker managing a shard of walkers with CUDA device isolation."""
    try:
        os.environ["CUDA_VISIBLE_DEVICES"] = str(device_id)
        os.environ["OPENMM_CUDA_DEVICE"] = "0"

        from ev71_loch_common import (  # noqa: PLC0415
            ca_restraints,
            finalise_sampler_system,
            make_dynamics,
            make_sampler,
            randomise_velocities,
            save_physical_system,
        )
        import sire as sr  # noqa: PLC0415
        import sire.system  # noqa: F401, PLC0415
        from gci_common import ghost_pool_size  # noqa: PLC0415

        walkers: dict[int, dict[str, Any]] = {}
        for spec in worker_specs:
            wid = int(spec["walker_id"])
            w_dir = Path(spec["walker_dir"])
            w_dir.mkdir(parents=True, exist_ok=True)
            system = sr.load(spec["prmtop"], spec["rst7"])
            sampler = make_sampler(
                system,
                attempts=int(spec["attempts"]),
                batch_size=int(spec["batch_size"]),
                seed=int(spec["seed"]),
                log_file=w_dir / f"{spec['prefix']}-w{wid:02d}-gcmc.log",
                ghost_file=w_dir / f"{spec['prefix']}-w{wid:02d}-ghosts.txt",
                ligand_resname=str(spec["ligand_resname"]),
                platform=str(spec["gcmc_platform"]),
                reference=str(spec["reference"]),
                radius=f"{float(spec['radius']):.12g} A",
                excess_chemical_potential=f"{float(spec['mu']):.12g} kcal/mol",
                standard_volume=f"{float(spec['standard_volume']):.12g} A^3",
                num_ghost_waters=int(spec["num_ghosts"]),
                adams_shift=float(spec["adams_shift"]),
                bulk_sampling_probability=0.0,
            )
            assert_loch_adams_matches(sampler, float(spec["target_b"]))
            gcmc_system = sampler.system()
            restraint_indices = list(ca_restraints(gcmc_system)) + [int(spec["dummy_index"])]
            dynamics = make_dynamics(
                gcmc_system,
                restraints=restraint_indices,
                platform=str(spec["md_platform"]),
                precision=str(spec["precision"]),
            )
            sampler.bind_dynamics(dynamics)
            context = dynamics.context()
            randomise_velocities(context, int(spec["seed"]))
            walkers[wid] = {
                "sampler": sampler,
                "dynamics": dynamics,
                "context": context,
                "current_b": float(spec["target_b"]),
                "prev_moves": 0,
                "prev_attempts": 0,
                "prev_ins": 0,
                "prev_dels": 0,
                "input_waters": int(spec["input_waters"]),
                "prefix": str(spec["prefix"]),
            }
        conn.send({"status": "ready", "worker_id": worker_id, "walker_ids": sorted(walkers)})

        while True:
            msg = conn.recv()
            cmd = msg["cmd"]
            if cmd == "step":
                assignments = msg["assignments"]
                md_steps = int(msg["md_steps"])
                results: dict[int, StepObservation] = {}
                for wid, wstate in walkers.items():
                    target_b = float(assignments[wid])
                    sampler = wstate["sampler"]
                    if abs(target_b - wstate["current_b"]) > 1.0e-12:
                        set_sampler_target_b(sampler, target_b)
                        wstate["current_b"] = target_b
                    wstate["dynamics"].run(md_steps)
                    context = wstate["context"]
                    sampler.move(context)
                    sphere_waters = _query_num_waters(sampler, context)
                    pool = int(ghost_pool_size(sampler))
                    if pool < 1:
                        raise RuntimeError(
                            f"Ghost reservoir exhausted on walker {wid} at B={target_b:+.4f}"
                        )
                    sampler.write_ghost_residues()

                    cur_moves = int(sampler.num_accepted_moves())
                    cur_attempts = int(sampler.num_accepted_attempts())
                    cur_ins = int(sampler.num_insertions())
                    cur_dels = int(sampler.num_deletions())
                    results[wid] = StepObservation(
                        walker_id=wid,
                        sphere_waters=sphere_waters,
                        ghost_pool=pool,
                        delta_accepted_moves=cur_moves - wstate["prev_moves"],
                        delta_accepted_attempts=cur_attempts - wstate["prev_attempts"],
                        delta_insertions=cur_ins - wstate["prev_ins"],
                        delta_deletions=cur_dels - wstate["prev_dels"],
                    )
                    wstate["prev_moves"] = cur_moves
                    wstate["prev_attempts"] = cur_attempts
                    wstate["prev_ins"] = cur_ins
                    wstate["prev_dels"] = cur_dels
                conn.send({"status": "ok", "results": results})
            elif cmd == "finalize":
                out_dirs = msg.get("state_dirs", {})
                for wid, wstate in walkers.items():
                    if wid in out_dirs:
                        state_dir = Path(out_dirs[wid])
                        final_system = finalise_sampler_system(wstate["sampler"], wstate["context"])
                        active_waters = _query_num_waters(wstate["sampler"], wstate["context"])
                        del active_waters
                        save_physical_system(
                            final_system,
                            state_dir / f"{wstate['prefix']}-gci-final",
                        )
                conn.send({"status": "finalized"})
            elif cmd == "shutdown":
                conn.send({"status": "closed"})
                break
            else:
                raise ValueError(f"Unknown worker command {cmd!r}")
    except BaseException as exc:  # noqa: BLE001 - propagate worker traceback cleanly
        try:
            conn.send({"status": "error", "error": f"worker {worker_id}: {exc}"})
        except OSError:
            pass
    finally:
        conn.close()


class MultiprocessLochBackend:
    """Spawn-based multiprocessing GPU worker pool holding Loch+OpenMM walkers."""

    def __init__(
        self,
        *,
        num_workers: int,
        devices: list[str],
        walker_specs: list[dict[str, Any]],
        md_steps: int,
    ) -> None:
        self._ctx = mp.get_context("spawn")
        self._md_steps = int(md_steps)
        n_workers = max(1, min(int(num_workers), len(walker_specs)))
        shards: list[list[dict[str, Any]]] = [[] for _ in range(n_workers)]
        for idx, spec in enumerate(walker_specs):
            shards[idx % n_workers].append(spec)

        self._workers: list[tuple[Any, Any]] = []
        for wid, shard in enumerate(shards):
            parent_conn, child_conn = self._ctx.Pipe()
            proc = self._ctx.Process(
                target=_worker_main,
                kwargs={
                    "conn": child_conn,
                    "worker_id": wid,
                    "device_id": devices[wid % len(devices)],
                    "worker_specs": shard,
                },
            )
            proc.start()
            child_conn.close()
            self._workers.append((proc, parent_conn))

        for proc, conn in self._workers:
            reply = conn.recv()
            if reply.get("status") != "ready":
                self.close()
                raise RuntimeError(reply.get("error", "Worker failed during initialization"))
            del proc

    def step(self, walker_assignments: dict[int, float]) -> dict[int, StepObservation]:
        for _, conn in self._workers:
            conn.send({
                "cmd": "step",
                "assignments": walker_assignments,
                "md_steps": self._md_steps,
            })
        combined: dict[int, StepObservation] = {}
        for _, conn in self._workers:
            reply = conn.recv()
            if reply.get("status") != "ok":
                raise RuntimeError(reply.get("error", "Worker failed during step"))
            combined.update(reply["results"])
        return combined

    def finalize_states(self, state_dirs: dict[int, Path]) -> None:
        payload = {wid: str(path) for wid, path in state_dirs.items()}
        for _, conn in self._workers:
            conn.send({"cmd": "finalize", "state_dirs": payload})
        for _, conn in self._workers:
            reply = conn.recv()
            if reply.get("status") != "finalized":
                raise RuntimeError(reply.get("error", "Worker failed during finalize"))

    def close(self) -> None:
        for proc, conn in self._workers:
            try:
                conn.send({"cmd": "shutdown"})
                conn.recv()
            except OSError:
                pass
            finally:
                try:
                    conn.close()
                except OSError:
                    pass
                proc.join(timeout=10.0)
                if proc.is_alive():
                    proc.terminate()
                    proc.join(timeout=5.0)


def run_rex_protocol(
    *,
    output_dir: Path,
    prefix: str,
    b_values: Sequence[float],
    step_fn: Callable[[dict[int, float]], dict[int, StepObservation]],
    cycles: int,
    attempts: int,
    md_steps: int,
    rex_seed: int,
    walker_seeds: Sequence[int],
    shared_metadata: dict[str, Any],
    swap_interval: int = 1,
    kt_kcal_per_mol_val: float = 0.0019872041 * TEMPERATURE_K,
    mu_hydration: float = MU_HYDRATION_DEFAULT,
    signature_base: dict[str, Any] | None = None,
    finalize_fn: Callable[[dict[int, Path]], None] | None = None,
) -> dict[str, Any]:
    """Execute the REX sampling loop and emit ``gci_analyse.py``-compatible windows."""
    started = time.time()
    sorted_b = validate_b_schedule(b_values)
    n_states = len(sorted_b)
    if len(walker_seeds) != n_states:
        raise ValueError("walker_seeds length must match b_values")
    if cycles < 1 or attempts < 1 or md_steps < 1 or swap_interval < 1:
        raise ValueError("cycles, attempts, md_steps, and swap_interval must be positive")

    out_root = output_dir.resolve()
    out_root.mkdir(parents=True, exist_ok=True)

    state_to_walker = list(range(n_states))
    walker_state_history: list[list[int]] = [[] for _ in range(n_states)]
    rng = np.random.default_rng(int(rex_seed))

    pair_attempts = [0] * (n_states - 1)
    pair_accepts = [0] * (n_states - 1)
    total_swaps_accepted = 0
    total_swaps_proposed = 0

    writers: list[_StateTitrationCsv] = []
    min_ghost_pool = [int(shared_metadata["num_ghost_waters"])] * n_states
    state_cum_moves = [0] * n_states
    state_cum_attempts = [0] * n_states
    state_cum_ins = [0] * n_states
    state_cum_dels = [0] * n_states

    for k in range(n_states):
        win_dir = out_root / f"window_{k:02d}"
        win_dir.mkdir(parents=True, exist_ok=True)
        writers.append(_StateTitrationCsv(win_dir / f"{prefix}_titration.csv"))

    radius = float(shared_metadata["radius_angstrom"])
    std_vol = float(shared_metadata["standard_volume_angstrom3"])
    adams_shift = float(shared_metadata["adams_shift"])
    vol_ratio_log = math.log(((4.0 * math.pi * radius**3) / 3.0) / std_vol)
    b_equil = float(mu_hydration) / float(kt_kcal_per_mol_val) + vol_ratio_log + adams_shift

    try:
        completed_md = 0
        for cycle in range(1, int(cycles) + 1):
            assignments = {state_to_walker[k]: sorted_b[k] for k in range(n_states)}
            observations = step_fn(assignments)
            completed_md += int(md_steps)

            walker_waters = [0] * n_states
            for k in range(n_states):
                wid = state_to_walker[k]
                obs = observations[wid]
                walker_waters[wid] = int(obs.sphere_waters)
                walker_state_history[wid].append(k)
                min_ghost_pool[k] = min(min_ghost_pool[k], int(obs.ghost_pool))
                state_cum_moves[k] += int(obs.delta_accepted_moves)
                state_cum_attempts[k] += int(obs.delta_accepted_attempts)
                state_cum_ins[k] += int(obs.delta_insertions)
                state_cum_dels[k] += int(obs.delta_deletions)
                writers[k].write(
                    step=cycle * int(attempts),
                    cycle=cycle,
                    md_steps_completed=completed_md,
                    sphere_waters=int(obs.sphere_waters),
                    accepted_moves=state_cum_moves[k],
                    accepted_attempts=state_cum_attempts[k],
                    insertions=state_cum_ins[k],
                    deletions=state_cum_dels[k],
                    ghost_pool=int(obs.ghost_pool),
                    walker_id=wid,
                )

            if cycle < int(cycles) and cycle % int(swap_interval) == 0:
                parity = ((cycle // int(swap_interval)) - 1) % 2
                before_attempts = sum(pair_attempts)
                state_to_walker, accepted_now = metropolis_swap_sweep(
                    sorted_b,
                    state_to_walker,
                    walker_waters,
                    rng,
                    parity,
                    pair_attempts=pair_attempts,
                    pair_accepts=pair_accepts,
                )
                total_swaps_accepted += accepted_now
                total_swaps_proposed += sum(pair_attempts) - before_attempts
    finally:
        for writer in writers:
            writer.close()

    if finalize_fn is not None:
        final_state_dirs = {
            state_to_walker[k]: out_root / f"window_{k:02d}" for k in range(n_states)
        }
        finalize_fn(final_state_dirs)

    impl = (
        signature_base.get("implementation")
        if signature_base and "implementation" in signature_base
        else implementation_signature(
            sources={
                "gci_rex.py": Path(__file__),
                "pipeline_utils.py": Path(__file__).with_name("pipeline_utils.py"),
            },
            distributions=("numpy",),
            modules=("numpy",),
        )
    )

    for k, target_b in enumerate(sorted_b):
        win_dir = out_root / f"window_{k:02d}"
        titration_csv = win_dir / f"{prefix}_titration.csv"
        titration_json = win_dir / f"{prefix}_titration.json"
        csv_audit = finite_csv(
            titration_csv,
            total_steps=int(cycles) * int(attempts),
            report_interval=int(attempts),
        )
        mu_val = float(kt_kcal_per_mol_val) * (target_b - adams_shift - vol_ratio_log)
        metadata = {
            **shared_metadata,
            "stage": "gci_rex_window",
            "window_index": k,
            "prefix": prefix,
            "target_b": target_b,
            "mu_kcal_per_mol": mu_val,
            "kt_kcal_per_mol": float(kt_kcal_per_mol_val),
            "mu_hydration_kcal_per_mol": float(mu_hydration),
            "equilibrium_b": b_equil,
            "minimum_ghost_pool": min_ghost_pool[k],
            "cycles": int(cycles),
            "attempts_per_cycle": int(attempts),
            "md_steps_per_cycle": int(md_steps),
            "total_gcmc_attempts": int(cycles) * int(attempts),
            "total_md_steps": int(cycles) * int(md_steps),
            "total_md_ps": float(cycles * md_steps * TIMESTEP_FS / 1000.0),
            "rex_seed": int(rex_seed),
            "titration_csv": titration_csv.name,
            "titration_csv_audit": csv_audit,
            "implementation": impl,
        }
        write_json_atomic(titration_json, metadata)
        win_sig = {
            **(signature_base or {}),
            "stage": "gci_rex_window",
            "window_index": k,
            "target_b": target_b,
            "rex_seed": int(rex_seed),
            "walker_seeds": [int(s) for s in walker_seeds],
            "implementation": impl,
        }
        complete_checkpoint(
            win_dir / "gci_window.complete.json",
            signature=win_sig,
            outputs=[titration_csv, titration_json],
            details={
                "window": {
                    "target_b": target_b,
                    "mu_kcal_per_mol": mu_val,
                    "minimum_ghost_pool": min_ghost_pool[k],
                },
                "titration_csv": csv_audit,
            },
        )

    pair_rates = [
        (pair_accepts[i] / pair_attempts[i]) if pair_attempts[i] > 0 else 0.0
        for i in range(n_states - 1)
    ]
    round_trips = compute_round_trips(walker_state_history, n_states)
    summary = {
        "stage": "gci_rex",
        "prefix": prefix,
        "b_schedule": sorted_b,
        "num_windows": n_states,
        "cycles": int(cycles),
        "attempts_per_cycle": int(attempts),
        "md_steps_per_cycle": int(md_steps),
        "swap_interval": int(swap_interval),
        "rex_seed": int(rex_seed),
        "walker_seeds": [int(s) for s in walker_seeds],
        "swap_attempts": pair_attempts,
        "swap_accepts": pair_accepts,
        "swap_acceptance_rate": pair_rates,
        "overall_swap_acceptance_rate": (
            total_swaps_accepted / total_swaps_proposed if total_swaps_proposed > 0 else 0.0
        ),
        "walker_round_trips": round_trips,
        "walker_state_history": walker_state_history,
        "final_state_to_walker": state_to_walker,
        "wall_seconds": round(time.time() - started, 3),
    }
    write_json_atomic(out_root / "gci_rex_summary.json", summary)
    return summary


def options(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prmtop", type=Path, required=True)
    parser.add_argument("--rst7", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument(
        "--sphere-centre",
        type=float,
        nargs=3,
        metavar=("X", "Y", "Z"),
        required=True,
    )
    parser.add_argument("--sphere-radius", type=float, required=True)
    parser.add_argument("--b-values", type=float, nargs="+", default=None)
    parser.add_argument("--b-min", type=float, default=None)
    parser.add_argument("--b-max", type=float, default=None)
    parser.add_argument("--num-windows", type=int, default=None)
    parser.add_argument("--standard-volume", type=float, default=GCI_STANDARD_VOLUME_ANGSTROM3)
    parser.add_argument("--adams-shift", type=float, default=0.0)
    parser.add_argument("--min-solute-clearance", type=float, default=2.0)
    parser.add_argument("--max-solute-distance", type=float, default=None)
    parser.add_argument("--require-waters-in-sphere", type=int, default=0)
    parser.add_argument("--num-ghosts", type=int, default=None)
    parser.add_argument("--mu-hydration", type=float, default=MU_HYDRATION_DEFAULT)
    parser.add_argument("--dummy-resname", default=GCI_DUMMY_RESNAME)
    parser.add_argument("--dummy-atomname", default=GCI_DUMMY_ATOMNAME)
    parser.add_argument("--dummy-resnum", type=int, default=GCI_DUMMY_RESNUM)
    parser.add_argument("--cycles", type=int, default=GCI_CYCLES)
    parser.add_argument("--attempts", type=int, default=GCI_ATTEMPTS)
    parser.add_argument("--md-steps", type=int, default=GCI_MD_STEPS)
    parser.add_argument("--swap-interval", type=int, default=1)
    parser.add_argument("--ligand-resname", default="LIG")
    parser.add_argument("--gcmc-platform", default="cuda", choices=("cuda", "opencl"))
    parser.add_argument("--md-platform", default="cuda", choices=("cuda", "opencl", "cpu"))
    parser.add_argument("--precision", default="mixed")
    parser.add_argument("--batch-size", type=int, default=DEFAULT_BATCH_SIZE)
    parser.add_argument("--num-workers", type=int, default=4)
    parser.add_argument("--devices", default="0", help="Comma-separated GPU device indices.")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED + GCI_SEED_OFFSET)
    parser.add_argument("--rex-seed", type=int, default=None)
    parser.add_argument("--save-final-frames", action="store_true")
    parser.add_argument("--force", action="store_true")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    opt = options(argv)
    b_values = resolve_b_schedule(
        b_values=opt.b_values,
        b_min=opt.b_min,
        b_max=opt.b_max,
        num_windows=opt.num_windows,
    )
    devices = _parse_devices(opt.devices)
    if opt.num_workers < 1:
        raise ValueError("--num-workers must be positive")
    if opt.cycles < 1 or opt.attempts < 1 or opt.md_steps < 1 or opt.swap_interval < 1:
        raise ValueError("cycles, attempts, md_steps, and swap_interval must be positive")

    from ev71_loch_common import (  # noqa: PLC0415
        TEMPERATURE_K as LOCH_TEMPERATURE_K,
        save_system,
        validate_output_prefix,
        validate_physical_water_topology,
        validate_single_ligand,
    )
    import sire as sr  # noqa: PLC0415
    import sire.system  # noqa: F401, PLC0415
    from gci_common import (  # noqa: PLC0415
        add_dummy_atom,
        kt_kcal_per_mol,
        mu_from_target_b,
        sphere_volume_angstrom3,
        suggested_num_ghosts,
        validate_dummy_atom,
        validate_reference_selection,
        validate_sphere_environment,
        validate_sphere_fits_box,
    )

    validate_output_prefix(Path(opt.prefix))
    input_top = opt.prmtop.resolve()
    input_rst = opt.rst7.resolve()
    output_dir = opt.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    radius = float(opt.sphere_radius)
    std_vol = float(opt.standard_volume)
    adams_shift = float(opt.adams_shift)
    centre = [float(v) for v in opt.sphere_centre]
    num_ghosts = (
        int(opt.num_ghosts)
        if opt.num_ghosts is not None
        else suggested_num_ghosts(radius, std_vol)
    )
    if num_ghosts < 1:
        raise ValueError("--num-ghosts must be positive")

    equilibrated = sr.load(str(input_top), str(input_rst))
    input_audit = validate_physical_water_topology(equilibrated, label="GCI REX input")
    validate_single_ligand(equilibrated, opt.ligand_resname)
    system, dummy_index, reference = add_dummy_atom(
        equilibrated,
        centre,
        resname=opt.dummy_resname,
        atomname=opt.dummy_atomname,
        resnum=opt.dummy_resnum,
    )
    validate_dummy_atom(
        system,
        centre=centre,
        resname=opt.dummy_resname,
        atomname=opt.dummy_atomname,
        label="GCI REX dummy atom",
    )
    validate_sphere_fits_box(system, radius)
    validate_sphere_environment(
        system,
        reference,
        radius,
        min_solute_clearance_angstrom=opt.min_solute_clearance,
        max_solute_distance_angstrom=opt.max_solute_distance,
        require_waters_in_sphere=opt.require_waters_in_sphere,
    )
    validate_reference_selection(system, reference)

    shared_top_prefix = output_dir / f"{opt.prefix}-rex-base"
    shared_paths = save_system(system, shared_top_prefix)

    temp_k = float(LOCH_TEMPERATURE_K)
    if abs(float(TEMPERATURE_K) - temp_k) > 1.0e-9:
        raise RuntimeError(
            f"Temperature mismatch: gci_rex.TEMPERATURE_K={TEMPERATURE_K} "
            f"!= ev71_loch_common.TEMPERATURE_K={temp_k}"
        )

    base_seed = int(opt.seed)
    walker_seeds = [base_seed + 1000 + w for w in range(len(b_values))]
    rex_seed = int(opt.rex_seed) if opt.rex_seed is not None else base_seed + 9000

    walker_specs = []
    for wid, target_b in enumerate(b_values):
        mu_k = mu_from_target_b(
            target_b,
            radius_angstrom=radius,
            standard_volume_angstrom3=std_vol,
            adams_shift=adams_shift,
            temperature_K=temp_k,
        )
        walker_specs.append({
            "walker_id": wid,
            "walker_dir": str(output_dir / "walkers" / f"walker_{wid:02d}"),
            "prmtop": str(shared_paths["prmtop"]),
            "rst7": str(shared_paths["rst7"]),
            "prefix": opt.prefix,
            "target_b": target_b,
            "mu": mu_k,
            "radius": radius,
            "standard_volume": std_vol,
            "adams_shift": adams_shift,
            "num_ghosts": num_ghosts,
            "attempts": int(opt.attempts),
            "batch_size": int(opt.batch_size),
            "seed": walker_seeds[wid],
            "ligand_resname": opt.ligand_resname,
            "gcmc_platform": opt.gcmc_platform,
            "md_platform": opt.md_platform,
            "precision": opt.precision,
            "reference": reference,
            "dummy_index": dummy_index,
            "input_waters": int(input_audit["water_molecules"]),
        })

    shared_metadata = {
        "input_prmtop_sha256": sha256(input_top),
        "input_rst7_sha256": sha256(input_rst),
        "radius_angstrom": radius,
        "sphere_volume_angstrom3": sphere_volume_angstrom3(radius),
        "standard_volume_angstrom3": std_vol,
        "adams_shift": adams_shift,
        "bulk_sampling_probability": 0.0,
        "temperature_K": temp_k,
        "sphere_centre_angstrom": centre,
        "dummy_resname": opt.dummy_resname,
        "dummy_atomname": opt.dummy_atomname,
        "dummy_resnum": int(opt.dummy_resnum),
        "dummy_atom_index": dummy_index,
        "reference": reference,
        "num_ghost_waters": num_ghosts,
        "cycles": int(opt.cycles),
        "attempts_per_cycle": int(opt.attempts),
        "md_steps_per_cycle": int(opt.md_steps),
    }

    backend = MultiprocessLochBackend(
        num_workers=opt.num_workers,
        devices=devices,
        walker_specs=walker_specs,
        md_steps=opt.md_steps,
    )
    try:
        summary = run_rex_protocol(
            output_dir=output_dir,
            prefix=opt.prefix,
            b_values=b_values,
            step_fn=backend.step,
            cycles=opt.cycles,
            attempts=opt.attempts,
            md_steps=opt.md_steps,
            rex_seed=rex_seed,
            walker_seeds=walker_seeds,
            shared_metadata=shared_metadata,
            swap_interval=opt.swap_interval,
            kt_kcal_per_mol_val=kt_kcal_per_mol(temp_k),
            mu_hydration=opt.mu_hydration,
            signature_base={
                "input_prmtop_sha256": sha256(input_top),
                "input_rst7_sha256": sha256(input_rst),
            },
            finalize_fn=backend.finalize_states if opt.save_final_frames else None,
        )
    finally:
        backend.close()

    print(
        f"GCI REX complete: {summary['num_windows']} states, "
        f"overall swap rate={summary['overall_swap_acceptance_rate']:.3f}, "
        f"round trips={summary['walker_round_trips']}",
        flush=True,
    )


if __name__ == "__main__":
    main()
