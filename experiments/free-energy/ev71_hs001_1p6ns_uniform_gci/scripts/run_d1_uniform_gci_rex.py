#!/usr/bin/env python3
"""Run one 44-window 320-cycle (1.60 ns/window) coupled CUDA replica-exchange uniform Loch GCI task.

Imports ``csbrt.gci_rex`` and ``csbrt.ev71_loch_common`` read-only without modifying any file
under ``csbrt/src/csbrt/``.
Builds persistent uniform 3D sphere + SO(3) Loch slots via ``make_sampler(..., fix_n0_hastings=False)``
paired once with ``attach_loch_fixes_and_wall_hooks(..., fix_n0_hastings=True)`` so empty-sphere
(``N = 0``) virtual-deletion masking occurs once (`50%`) and both ``host_rng`` and ``hastings_rng``
bit-generator states are saved and restored per walker across multiplexed CUDA slots.
Steps OpenMM ``context.getIntegrator().step(md_steps)`` directly (avoiding ``sire/mol/_dynamics.py``
50-step ThreadPool chunking and swap-file growth across 14,080 walker-cycles), logs per-cycle
``E/P/T/V/Density`` diagnostics, evaluates ``GC-TI``, ``Ross-2017``, ``adjacent two-state BAR``,
and ``44-window 1D GC-MBAR`` free energies, reconciles Guard-8 ``K = 4`` packed GPU-hours, and
writes ``data/receipts/task_XX.receipt.json`` atomically.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import gc
import hashlib
import json
import math
import multiprocessing as mp
import os
from pathlib import Path
import random
import sys
import time
from typing import Any, Sequence

os.environ.setdefault("PYMBAR_DISABLE_JAX", "1")

import numpy as np


KJ_PER_KCAL = 4.184
AMU_TO_G = 1.0 / 6.02214076e23
NM3_TO_CM3 = 1.0e-21
KJ_NM3_TO_BAR = 16.60539067
R_KJ_PER_MOL_K = 0.00831446261815324

THERMO_CSV_COLUMNS = [
    "cycle",
    "walker_id",
    "Potential Energy (kJ/mole)",
    "Kinetic Energy (kJ/mole)",
    "Temperature (K)",
    "Box Volume (nm^3)",
    "Density (g/mL)",
    "Pressure (bar)",
]


def _ensure_csbrt_on_path(csbrt_dir: Path) -> None:
    for p in (str(csbrt_dir.parent), str(csbrt_dir)):
        if p not in sys.path:
            sys.path.insert(0, p)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for blk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(blk)
    return h.hexdigest()


def write_json_atomic(path: Path, doc: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def build_uniform_loch_sampler_with_rngs(
    system: Any,
    *,
    make_sampler_fn: Any,
    attach_fixes_fn: Any,
    attempts: int,
    batch_size: int,
    seed: int,
    log_file: Path,
    ghost_file: Path,
    ligand_resname: str,
    platform: str,
    reference: str,
    radius_str: str,
    mu_str: str,
    standard_volume_str: str,
    num_ghost_waters: int,
    adams_shift: float = 0.0,
    fix_n0_hastings: bool = True,
) -> tuple[Any, dict[str, np.random.Generator]]:
    """Build uniform Loch sampler with single N = 0 Hastings wrapper and exposed (host_rng, hastings_rng)."""
    sampler = make_sampler_fn(
        system,
        attempts=int(attempts),
        batch_size=int(batch_size),
        seed=int(seed),
        log_file=log_file,
        ghost_file=ghost_file,
        ligand_resname=str(ligand_resname),
        platform=str(platform),
        reference=str(reference),
        radius=str(radius_str),
        excess_chemical_potential=str(mu_str),
        standard_volume=str(standard_volume_str),
        num_ghost_waters=int(num_ghost_waters),
        adams_shift=float(adams_shift),
        bulk_sampling_probability=0.0,
        fix_n0_hastings=False,
    )
    rngs = attach_fixes_fn(
        sampler,
        seed=int(seed),
        fix_n0_hastings=bool(fix_n0_hastings),
        wall_sync_info=None,
    )
    sampler._csbrt_n0_hastings_attached = True
    sampler._csbrt_n0_hastings_enabled = bool(fix_n0_hastings)
    return sampler, rngs


def _logsumexp_1d(arr: np.ndarray) -> float:
    m = float(np.max(arr))
    if not math.isfinite(m):
        return m
    return m + float(math.log(np.sum(np.exp(arr - m))))


def _solve_two_state_bar_1d(w_f: np.ndarray, w_r: np.ndarray) -> tuple[float, float]:
    """Exact two-state Bennett Acceptance Ratio solver and asymptotic uncertainty."""
    wf = np.asarray(w_f, dtype=np.float64).reshape(-1)
    wr = np.asarray(w_r, dtype=np.float64).reshape(-1)
    n_f = float(wf.size)
    n_r = float(wr.size)
    if n_f < 1.0 or n_r < 1.0:
        return 0.0, float("nan")
    m_ratio = math.log(n_f / n_r)

    def _fermi_diff(c: float) -> float:
        arg_f = np.clip(m_ratio + wf - c, -500.0, 500.0)
        arg_r = np.clip(-m_ratio + wr + c, -500.0, 500.0)
        lhs = float(np.mean(1.0 / (1.0 + np.exp(arg_f))))
        rhs = float(np.mean(1.0 / (1.0 + np.exp(arg_r))))
        return lhs - rhs

    lo = -max(50.0, float(np.max(np.abs(wf))) + float(np.max(np.abs(wr))) + 10.0)
    hi = -lo
    f_lo = _fermi_diff(lo)
    f_hi = _fermi_diff(hi)
    if f_lo * f_hi > 0.0:
        df_est = 0.5 * (float(np.mean(wf)) - float(np.mean(wr)))
    else:
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if abs(hi - lo) < 1.0e-12:
                break
            if _fermi_diff(mid) * f_lo <= 0.0:
                hi = mid
                f_hi = _fermi_diff(mid)
            else:
                lo = mid
                f_lo = _fermi_diff(mid)
        df_est = 0.5 * (lo + hi)

    arg_f = np.clip(m_ratio + wf - df_est, -500.0, 500.0)
    arg_r = np.clip(-m_ratio + wr + df_est, -500.0, 500.0)
    p_f = 1.0 / (1.0 + np.exp(arg_f))
    p_r = 1.0 / (1.0 + np.exp(arg_r))
    denom = float(np.sum(p_f * (1.0 - p_f)) + np.sum(p_r * (1.0 - p_r)))
    if denom <= 1.0e-12:
        se_est = 0.0
    else:
        var_est = (1.0 / denom) - ((n_f + n_r) / (n_f * n_r))
        se_est = math.sqrt(max(0.0, var_est))
    return float(df_est), float(se_est)


def compute_grand_canonical_bar(
    b_points: np.ndarray,
    occupancy_rows_by_state: list[np.ndarray],
    kt: float,
    b_equil: float,
) -> dict[str, Any]:
    """Compute adjacent two-state BAR free energies across the 1D Adams schedule."""
    b_arr = np.asarray(b_points, dtype=np.float64).reshape(-1)
    m_states = int(b_arr.size)
    if len(occupancy_rows_by_state) != m_states or m_states < 2:
        raise ValueError("BAR requires at least 2 states matching b_points")

    use_pymbar = False
    try:
        import pymbar.other_estimators  # noqa: PLC0415

        use_pymbar = True
    except Exception:  # noqa: BLE001
        use_pymbar = False

    pair_df: list[float] = []
    pair_se: list[float] = []
    f_bar = np.zeros(m_states, dtype=np.float64)
    var_cum = np.zeros(m_states, dtype=np.float64)

    for k in range(m_states - 1):
        db = float(b_arr[k + 1] - b_arr[k])
        n_lo = np.asarray(occupancy_rows_by_state[k], dtype=np.float64).reshape(-1)
        n_hi = np.asarray(occupancy_rows_by_state[k + 1], dtype=np.float64).reshape(-1)
        if np.ptp(n_lo) == 0.0 and np.ptp(n_hi) == 0.0 and float(n_lo[0]) == float(n_hi[0]):
            df_k = -db * float(n_lo[0])
            se_k = 0.0
            pair_df.append(float(df_k))
            pair_se.append(float(se_k))
            f_bar[k + 1] = f_bar[k] + df_k
            var_cum[k + 1] = var_cum[k]
            continue
        w_f = -db * n_lo
        w_r = db * n_hi
        if use_pymbar:
            try:
                res = pymbar.other_estimators.bar(w_f, w_r)
                df_k = float(res["Delta_f"])
                se_k = float(res["dDelta_f"])
            except Exception:  # noqa: BLE001
                df_k, se_k = _solve_two_state_bar_1d(w_f, w_r)
        else:
            df_k, se_k = _solve_two_state_bar_1d(w_f, w_r)
        if not math.isfinite(se_k):
            se_k = 0.0
        pair_df.append(float(df_k))
        pair_se.append(float(se_k))
        f_bar[k + 1] = f_bar[k] + df_k
        var_cum[k + 1] = var_cum[k] + se_k * se_k

    b_target = float(b_equil)
    if b_target <= float(b_arr[0]):
        f_eq = 0.0
        var_eq = 0.0
    elif b_target >= float(b_arr[-1]):
        f_eq = float(f_bar[-1])
        var_eq = float(var_cum[-1])
    else:
        idx_hi = int(np.searchsorted(b_arr, b_target, side="right"))
        idx_lo = max(0, min(m_states - 2, idx_hi - 1))
        b_lo = float(b_arr[idx_lo])
        b_hi = float(b_arr[idx_lo + 1])
        df_bracket = float(pair_df[idx_lo])
        se_bracket = float(pair_se[idx_lo])
        frac = (b_target - b_lo) / max(1.0e-12, b_hi - b_lo)

        n_lo = np.asarray(occupancy_rows_by_state[idx_lo], dtype=np.float64).reshape(-1)
        n_hi = np.asarray(occupancy_rows_by_state[idx_lo + 1], dtype=np.float64).reshape(-1)
        n_both = np.concatenate([n_lo, n_hi])
        log_n0 = math.log(float(n_lo.size))
        log_n1 = math.log(float(n_hi.size)) + df_bracket
        t0 = log_n0 + b_lo * n_both
        t1 = log_n1 + b_hi * n_both
        t_max = np.maximum(t0, t1)
        log_den = t_max + np.log(np.exp(t0 - t_max) + np.exp(t1 - t_max))
        f_rel_lo = -_logsumexp_1d(b_target * n_both - log_den)
        f_eq = float(f_bar[idx_lo] + f_rel_lo)
        var_eq = float(var_cum[idx_lo] + (frac * se_bracket) ** 2)

    return {
        "solver": "pymbar_bar" if use_pymbar else "exact_1d_bar",
        "dg_bar_kcal_mol": float(kt) * float(f_eq),
        "dg_bar_se_kcal_mol": float(kt) * math.sqrt(max(0.0, float(var_eq))),
        "adjacent_df": pair_df,
        "adjacent_df_se": pair_se,
        "f_states": [float(v) for v in f_bar],
    }


def compute_system_dof_and_masses(
    system: Any,
    water_oxy_arr: np.ndarray,
) -> tuple[int, float, float]:
    """Return exact OpenMM kinetic DOF count, total mass (amu), and single-water mass (amu)."""
    import openmm  # noqa: PLC0415
    from openmm import unit  # noqa: PLC0415

    n_particles = int(system.getNumParticles())
    masses = np.array(
        [float(system.getParticleMass(i).value_in_unit(unit.dalton)) for i in range(n_particles)],
        dtype=np.float64,
    )
    n_massive = int(np.count_nonzero(masses > 0.0))
    n_constraints = int(system.getNumConstraints())
    has_cm = any(isinstance(f, openmm.CMMotionRemover) for f in system.getForces())
    n_dof = max(1, 3 * n_massive - n_constraints - (3 if has_cm else 0))
    total_mass_amu = float(np.sum(masses))

    if water_oxy_arr.size > 0:
        o0 = int(water_oxy_arr[0])
        if o0 + 2 < n_particles:
            water_mol_mass_amu = float(masses[o0] + masses[o0 + 1] + masses[o0 + 2])
        else:
            water_mol_mass_amu = 18.01528
    else:
        water_mol_mass_amu = 18.01528
    return n_dof, total_mass_amu, water_mol_mass_amu


class MoleculeVirialHelper:
    """Molecular-COM isotropic volume-perturbation virial pressure and density evaluator."""

    def __init__(
        self,
        context: Any,
        *,
        water_oxy_arr: np.ndarray,
        total_mass_amu: float,
        water_mol_mass_amu: float,
        eps: float = 1.0e-4,
    ) -> None:
        self._eps = float(eps)
        self._s_plus = (1.0 + self._eps) ** (1.0 / 3.0)
        self._s_minus = (1.0 - self._eps) ** (1.0 / 3.0)
        self._total_mass_amu = float(total_mass_amu)
        self._water_mol_mass_amu = float(water_mol_mass_amu)

        sys_obj = context.getSystem()
        n_particles = int(sys_obj.getNumParticles())
        water_oxy_set = set(int(x) for x in water_oxy_arr.tolist())
        mols = context.getMolecules()

        self._atom_mol_id = np.zeros(n_particles, dtype=np.int64)
        self._n_mols = len(mols)
        mol_sizes = np.ones(self._n_mols, dtype=np.float64)
        n_nonwater_active_mol = 0
        for m_id, atom_tup in enumerate(mols):
            mol_sizes[m_id] = float(max(1, len(atom_tup)))
            is_water = any(int(a) in water_oxy_set for a in atom_tup)
            is_zero_mass = all(
                float(sys_obj.getParticleMass(int(a))._value) <= 0.0 for a in atom_tup
            )
            if not is_water and not is_zero_mass:
                n_nonwater_active_mol += 1
            for a in atom_tup:
                self._atom_mol_id[int(a)] = m_id

        self._inv_mol_size = (1.0 / mol_sizes)[:, None]
        self._n_nonwater_active_mol = int(n_nonwater_active_mol)

    def _scale_positions_molecular(self, pos_nm: np.ndarray, scale: float) -> np.ndarray:
        mol_sums = np.zeros((self._n_mols, 3), dtype=np.float64)
        np.add.at(mol_sums, self._atom_mol_id, pos_nm)
        mol_coms = mol_sums * self._inv_mol_size
        return pos_nm + (float(scale) - 1.0) * mol_coms[self._atom_mol_id]

    def sample(
        self,
        context: Any,
        *,
        pos_nm: np.ndarray,
        box_nm: np.ndarray,
        kinetic_temp_K: float,
        water_state: np.ndarray,
        compute_pressure: bool = True,
    ) -> dict[str, float]:
        from openmm import Vec3, unit  # noqa: PLC0415

        vol_nm3 = abs(float(np.linalg.det(box_nm)))
        n_active_wat = int(np.count_nonzero(water_state != 0))
        n_ghost_wat = int(water_state.size - n_active_wat)
        active_mass_amu = max(0.0, self._total_mass_amu - n_ghost_wat * self._water_mol_mass_amu)
        density_g_cm3 = (active_mass_amu * AMU_TO_G) / (vol_nm3 * NM3_TO_CM3)

        pressure_bar = float("nan")
        if compute_pressure:
            pos_plus = self._scale_positions_molecular(pos_nm, self._s_plus)
            box_plus = tuple(
                Vec3(float(v[0]), float(v[1]), float(v[2])) for v in (self._s_plus * box_nm)
            ) * unit.nanometer
            context.setPeriodicBoxVectors(*box_plus)
            context.setPositions(pos_plus * unit.nanometer)
            u_plus_kj = float(
                context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
            )

            pos_minus = self._scale_positions_molecular(pos_nm, self._s_minus)
            box_minus = tuple(
                Vec3(float(v[0]), float(v[1]), float(v[2])) for v in (self._s_minus * box_nm)
            ) * unit.nanometer
            context.setPeriodicBoxVectors(*box_minus)
            context.setPositions(pos_minus * unit.nanometer)
            u_minus_kj = float(
                context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
            )

            box_orig = tuple(
                Vec3(float(v[0]), float(v[1]), float(v[2])) for v in box_nm
            ) * unit.nanometer
            context.setPeriodicBoxVectors(*box_orig)
            context.setPositions(pos_nm * unit.nanometer)

            du_dv_kj_nm3 = (u_plus_kj - u_minus_kj) / (2.0 * self._eps * vol_nm3)
            n_active_mol = self._n_nonwater_active_mol + n_active_wat
            p_kin_kj_nm3 = (float(n_active_mol) * R_KJ_PER_MOL_K * float(kinetic_temp_K)) / vol_nm3
            pressure_bar = (p_kin_kj_nm3 - du_dv_kj_nm3) * KJ_NM3_TO_BAR

        return {
            "volume_nm3": float(vol_nm3),
            "density_g_cm3": float(density_g_cm3),
            "pressure_bar": float(pressure_bar),
        }


def _uniform_worker_main(
    conn: Any,
    *,
    worker_id: int,
    device_id: str,
    worker_specs: list[dict[str, Any]],
    csbrt_dir_str: str,
    max_active_contexts: int = 2,
    pressure_stride: int = 2,
) -> None:
    """Persistent GPU worker multiplexing 44 walkers onto bounded uniform Loch + OpenMM slots."""
    slots: list[dict[str, Any]] = []
    dcd_streams: dict[str, tuple[Any, Any]] = {}
    try:
        os.environ["CUDA_VISIBLE_DEVICES"] = str(device_id)
        os.environ["OPENMM_CUDA_DEVICE"] = "0"
        os.environ["PYMBAR_DISABLE_JAX"] = "1"
        _ensure_csbrt_on_path(Path(csbrt_dir_str))

        import loch  # noqa: F401, PLC0415
        from openmm import app, unit  # noqa: PLC0415
        import sire as sr  # noqa: PLC0415
        import sire.system  # noqa: F401, PLC0415

        from csbrt.ev71_loch_common import (  # noqa: PLC0415
            CA_RESTRAINT_K,
            ca_restraints,
            finalise_sampler_system,
            make_dynamics,
            make_sampler,
            save_openmm_state_xml,
            save_physical_system,
            save_system,
        )
        from csbrt.gci_common import (  # noqa: PLC0415
            ghost_pool_size,
            mu_from_target_b,
            validate_dummy_particle,
        )
        from csbrt.gci_rex import (  # noqa: PLC0415
            StepObservation,
            TEMPERATURE_K,
            TIMESTEP_FS,
            _count_sphere_waters_from_arrays,
            _derive_walker_subseeds,
            _maybe_delete_initial_waters,
            assert_loch_adams_matches,
            attach_loch_fixes_and_wall_hooks,
            set_sampler_target_b,
            write_openmm_dcd_frame,
        )

        if not worker_specs:
            conn.send({"status": "ready", "worker_id": worker_id, "walker_ids": [], "meta": {}})
            return

        first = worker_specs[0]
        w0_seeds = _derive_walker_subseeds(int(first["seed"]))
        random.seed(w0_seeds["python_numpy_seed"])
        np.random.seed(w0_seeds["python_numpy_seed"])

        base_system = sr.load(first["prmtop"], first["rst7"])
        n_slots = max(1, min(int(max_active_contexts), len(worker_specs)))
        nominal_radius = float(first["radius"])
        backbone_k_req = float(first.get("backbone_k_kj_mol_nm2", CA_RESTRAINT_K))
        dcd_stride_cfg = int(first.get("dcd_stride", 0))
        md_steps_cfg = int(first.get("md_steps", 2500))
        fix_n0_hastings = bool(first.get("fix_n0_hastings", True))

        n_ca_atoms = 0
        for s_idx in range(n_slots):
            spec_s = worker_specs[s_idx]
            s_seeds = _derive_walker_subseeds(int(spec_s["seed"]))
            s_dir = Path(spec_s["walker_dir"])
            s_dir.mkdir(parents=True, exist_ok=True)
            init_b = float(spec_s["target_b"])
            init_mu = mu_from_target_b(
                init_b,
                radius_angstrom=nominal_radius,
                standard_volume_angstrom3=float(spec_s["standard_volume"]),
                adams_shift=float(spec_s["adams_shift"]),
                temperature_K=TEMPERATURE_K,
            )
            sampler, rngs = build_uniform_loch_sampler_with_rngs(
                base_system.clone(),
                make_sampler_fn=make_sampler,
                attach_fixes_fn=attach_loch_fixes_and_wall_hooks,
                attempts=int(spec_s["attempts"]),
                batch_size=int(spec_s["batch_size"]),
                seed=s_seeds["loch_seed"],
                log_file=s_dir / f"{spec_s['prefix']}-slot{s_idx:02d}-gcmc.log",
                ghost_file=s_dir / f"{spec_s['prefix']}-slot{s_idx:02d}-ghosts.txt",
                ligand_resname=str(spec_s["ligand_resname"]),
                platform=str(spec_s["gcmc_platform"]),
                reference=str(spec_s["reference"]),
                radius_str=f"{nominal_radius:.12g} A",
                mu_str=f"{init_mu:.12g} kcal/mol",
                standard_volume_str=f"{float(spec_s['standard_volume']):.12g} A^3",
                num_ghost_waters=int(spec_s["num_ghosts"]),
                adams_shift=float(spec_s["adams_shift"]),
                fix_n0_hastings=fix_n0_hastings,
            )
            assert_loch_adams_matches(sampler, init_b)
            set_sampler_target_b(sampler, init_b, b_volume_shift=0.0)

            gcmc_system = sampler.system()
            ca_idx = list(ca_restraints(gcmc_system))
            n_ca_atoms = len(ca_idx)
            restraint_indices = ca_idx + [int(spec_s["dummy_index"])]
            dynamics = make_dynamics(
                gcmc_system,
                restraints=restraint_indices,
                restraint_k_kj_mol_nm2=backbone_k_req,
                platform=str(spec_s["md_platform"]),
                precision=str(spec_s["precision"]),
            )
            context = dynamics.context()
            context.getIntegrator().setRandomNumberSeed(s_seeds["langevin_seed"])
            context.reinitialize(preserveState=True)
            sampler.bind_dynamics(dynamics)
            validate_dummy_particle(context, int(spec_s["dummy_index"]))

            _maybe_delete_initial_waters(
                sampler,
                dynamics,
                context,
                bool(spec_s.get("delete_initial_waters", False)),
            )

            water_oxy_slot = np.asarray(getattr(sampler, "_water_indices"), dtype=np.int64)
            n_dof, tot_mass_amu, wat_mass_amu = compute_system_dof_and_masses(
                context.getSystem(), water_oxy_slot
            )
            virial_helper = MoleculeVirialHelper(
                context,
                water_oxy_arr=water_oxy_slot,
                total_mass_amu=tot_mass_amu,
                water_mol_mass_amu=wat_mass_amu,
            )

            slots.append({
                "sampler": sampler,
                "dynamics": dynamics,
                "context": context,
                "host_rng": rngs["host_rng"],
                "hastings_rng": rngs["hastings_rng"],
                "loaded_wid": None,
                "n_dof": n_dof,
                "n_particles": int(context.getSystem().getNumParticles()),
                "virial": virial_helper,
            })

        del base_system
        gc.collect()

        slot0 = slots[0]
        shared_omm_topology = None
        shared_ghost_top_paths: dict[str, str] = {}
        if dcd_stride_cfg >= 1 and worker_id == 0:
            out_root_w = Path(first["output_dir"])
            shared_ghost_top_paths = save_system(
                slot0["sampler"].system(),
                out_root_w / f"{first['prefix']}-rex-loch-ghosts",
            )
            shared_omm_topology = app.AmberPrmtopFile(shared_ghost_top_paths["prmtop"]).topology

        st0 = slot0["context"].getState(getPositions=True)
        base_pos_nm = np.asarray(
            st0.getPositions(asNumpy=True).value_in_unit(unit.nanometer),
            dtype=np.float64,
        )
        base_box_nm = np.asarray(
            st0.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer),
            dtype=np.float64,
        )
        base_box_a = 10.0 * base_box_nm
        base_wstate = np.asarray(slot0["sampler"].water_state(), dtype=np.int32).copy()
        base_ghost_res = [int(x) for x in slot0["sampler"].ghost_residues()]
        water_oxy_arr = np.asarray(getattr(slot0["sampler"], "_water_indices"), dtype=np.int64)

        walkers: dict[int, dict[str, Any]] = {}
        for idx_spec, spec in enumerate(worker_specs):
            wid = int(spec["walker_id"])
            Path(spec["walker_dir"]).mkdir(parents=True, exist_ok=True)
            subseeds = _derive_walker_subseeds(int(spec["seed"]))
            slot_use = slots[idx_spec % n_slots]
            ctx_use = slot_use["context"]
            ctx_use.setPositions(base_pos_nm * unit.nanometer)
            ctx_use.setVelocitiesToTemperature(
                TEMPERATURE_K * unit.kelvin,
                subseeds["velocity_seed"],
            )
            vel_nm_ps = np.asarray(
                ctx_use.getState(getVelocities=True)
                .getVelocities(asNumpy=True)
                .value_in_unit(unit.nanometer / unit.picosecond),
                dtype=np.float64,
            )
            slot_use["loaded_wid"] = None
            w_ss = np.random.SeedSequence(subseeds["loch_seed"]).spawn(2)
            walkers[wid] = {
                "slot_idx": idx_spec % n_slots,
                "pos_nm": base_pos_nm.copy(),
                "vel_nm_ps": vel_nm_ps,
                "box_nm": base_box_nm.copy(),
                "box_a": base_box_a.copy(),
                "water_state": base_wstate.copy(),
                "ghost_residues": list(base_ghost_res),
                "host_rng_state": np.random.default_rng(w_ss[0]).bit_generator.state,
                "hastings_rng_state": np.random.default_rng(w_ss[1]).bit_generator.state,
                "subseeds": subseeds,
                "dummy_index": int(spec["dummy_index"]),
                "nominal_radius": nominal_radius,
                "prefix": str(spec["prefix"]),
            }

        conn.send({
            "status": "ready",
            "worker_id": worker_id,
            "walker_ids": sorted(walkers),
            "meta": {
                "n_ca_restraints": n_ca_atoms,
                "n_ca_free_in_pocket": 0,
                "backbone_k_pocket_kj_mol_nm2": max(0.0, backbone_k_req),
                "free_pocket_radius_a": 0.0,
                "dcd_stride": dcd_stride_cfg,
                "shared_ghost_topology_pdb": (
                    Path(shared_ghost_top_paths["pdb"]).name if shared_ghost_top_paths else ""
                ),
                "max_active_contexts_per_worker": n_slots,
                "loch_capture_radius_a": nominal_radius,
                "b_volume_shift": 0.0,
                "proposal_mode": "uniform",
                "fix_n0_hastings": fix_n0_hastings,
                "n_dof": int(slot0["n_dof"]),
                "pressure_stride": int(pressure_stride),
            },
        })

        cycle_counter = 0
        while True:
            msg = conn.recv()
            cmd = msg["cmd"]
            if cmd == "step":
                cycle_counter += 1
                assignments = msg["assignments"]
                md_steps = int(msg["md_steps"])
                do_pressure = (int(pressure_stride) >= 1) and (cycle_counter % int(pressure_stride) == 0)
                results: dict[int, StepObservation] = {}
                thermo_by_wid: dict[int, dict[str, float]] = {}

                for wid, wstate in walkers.items():
                    slot = slots[int(wstate["slot_idx"])]
                    sampler = slot["sampler"]
                    dynamics = slot["dynamics"]
                    context = slot["context"]

                    if slot["loaded_wid"] != wid:
                        context.setPositions(wstate["pos_nm"] * unit.nanometer)
                        context.setVelocities(
                            wstate["vel_nm_ps"] * (unit.nanometer / unit.picosecond)
                        )
                        sampler._set_water_state(
                            context,
                            states=wstate["water_state"],
                            force=True,
                        )
                        slot["loaded_wid"] = wid

                    slot["host_rng"].bit_generator.state = wstate["host_rng_state"]
                    slot["hastings_rng"].bit_generator.state = wstate["hastings_rng_state"]

                    target_b = float(assignments[wid])
                    set_sampler_target_b(sampler, target_b, b_volume_shift=0.0)

                    pos_pre_a = 10.0 * wstate["pos_nm"]
                    pre_md_waters = _count_sphere_waters_from_arrays(
                        pos_pre_a,
                        wstate["box_a"],
                        water_oxy_arr,
                        wstate["water_state"],
                        centre_a=pos_pre_a[int(wstate["dummy_index"])],
                        radius_a=float(wstate["nominal_radius"]),
                    )

                    prev_moves = int(sampler.num_accepted_moves())
                    prev_attempts = int(sampler.num_accepted_attempts())
                    prev_ins = int(sampler.num_insertions())
                    prev_dels = int(sampler.num_deletions())

                    # Step OpenMM integrator directly (ev71_loch_common.py:585-607) to prevent
                    # sire/mol/_dynamics.py 50-step ThreadPool chunking and temp_traj_* swap growth.
                    integrator = context.getIntegrator() if hasattr(context, "getIntegrator") else None
                    if integrator is not None:
                        integrator.step(md_steps)
                    else:
                        dynamics.run(md_steps, save_frequency=0, auto_fix_minimise=False)

                    st_post_md = context.getState(getPositions=True, getEnergy=True)
                    pos_post_md_nm = np.asarray(
                        st_post_md.getPositions(asNumpy=True).value_in_unit(unit.nanometer),
                        dtype=np.float64,
                    )
                    box_post_md_nm = np.asarray(
                        st_post_md.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer),
                        dtype=np.float64,
                    )
                    pos_post_md_a = 10.0 * pos_post_md_nm
                    pot_kj = float(
                        st_post_md.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
                    )
                    kin_kj = float(
                        st_post_md.getKineticEnergy().value_in_unit(unit.kilojoules_per_mole)
                    )
                    if not math.isfinite(pot_kj) or not math.isfinite(kin_kj):
                        raise RuntimeError(
                            f"Non-finite OpenMM energy on walker {wid}: pot={pot_kj}, kin={kin_kj}"
                        )
                    ke_per_atom_kcal = (kin_kj / KJ_PER_KCAL) / max(1, int(slot["n_particles"]))
                    if ke_per_atom_kcal > 1000.0:
                        raise RuntimeError(
                            f"Unstable kinetic energy on walker {wid}: {ke_per_atom_kcal:.2f} kcal/mol/atom"
                        )
                    kinetic_temp_k = (2.0 * kin_kj) / (float(slot["n_dof"]) * R_KJ_PER_MOL_K)
                    if not math.isfinite(kinetic_temp_k):
                        raise RuntimeError(f"Non-finite kinetic temperature on walker {wid}")

                    thermo_sample = slot["virial"].sample(
                        context,
                        pos_nm=pos_post_md_nm,
                        box_nm=box_post_md_nm,
                        kinetic_temp_K=kinetic_temp_k,
                        water_state=wstate["water_state"],
                        compute_pressure=do_pressure,
                    )
                    thermo_by_wid[wid] = {
                        "pot_kj_mol": pot_kj,
                        "kin_kj_mol": kin_kj,
                        "temperature_K": kinetic_temp_k,
                        **thermo_sample,
                    }

                    post_md_waters = _count_sphere_waters_from_arrays(
                        pos_post_md_a,
                        10.0 * box_post_md_nm,
                        water_oxy_arr,
                        wstate["water_state"],
                        centre_a=pos_post_md_a[int(wstate["dummy_index"])],
                        radius_a=float(wstate["nominal_radius"]),
                    )

                    sampler.move(context)

                    st_end = context.getState(getPositions=True, getVelocities=True)
                    wstate["pos_nm"] = np.asarray(
                        st_end.getPositions(asNumpy=True).value_in_unit(unit.nanometer),
                        dtype=np.float64,
                    )
                    wstate["box_nm"] = np.asarray(
                        st_end.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer),
                        dtype=np.float64,
                    )
                    wstate["box_a"] = 10.0 * wstate["box_nm"]
                    wstate["vel_nm_ps"] = np.asarray(
                        st_end.getVelocities(asNumpy=True).value_in_unit(
                            unit.nanometer / unit.picosecond
                        ),
                        dtype=np.float64,
                    )
                    wstate["water_state"] = np.asarray(
                        sampler.water_state(), dtype=np.int32
                    ).copy()
                    wstate["ghost_residues"] = [int(x) for x in sampler.ghost_residues()]
                    wstate["host_rng_state"] = slot["host_rng"].bit_generator.state
                    wstate["hastings_rng_state"] = slot["hastings_rng"].bit_generator.state

                    pos_end_a = 10.0 * wstate["pos_nm"]
                    sphere_waters = _count_sphere_waters_from_arrays(
                        pos_end_a,
                        wstate["box_a"],
                        water_oxy_arr,
                        wstate["water_state"],
                        centre_a=pos_end_a[int(wstate["dummy_index"])],
                        radius_a=float(wstate["nominal_radius"]),
                    )
                    total_active = int(np.count_nonzero(wstate["water_state"] != 0))
                    pool = int(ghost_pool_size(sampler))
                    if pool < 1:
                        raise RuntimeError(
                            f"Ghost reservoir exhausted on walker {wid} at B={target_b:+.4f}"
                        )

                    cur_moves = int(sampler.num_accepted_moves())
                    cur_attempts = int(sampler.num_accepted_attempts())
                    cur_ins = int(sampler.num_insertions())
                    cur_dels = int(sampler.num_deletions())
                    results[wid] = StepObservation(
                        walker_id=wid,
                        sphere_waters=sphere_waters,
                        ghost_pool=pool,
                        delta_accepted_moves=cur_moves - prev_moves,
                        delta_accepted_attempts=cur_attempts - prev_attempts,
                        delta_insertions=cur_ins - prev_ins,
                        delta_deletions=cur_dels - prev_dels,
                        pre_md_waters=pre_md_waters,
                        post_md_waters=post_md_waters,
                        total_active_waters=total_active,
                        post_md_potential_kj_mol=pot_kj,
                        outer_bulk_violations=0,
                    )
                conn.send({"status": "ok", "results": results, "thermo": thermo_by_wid})
            elif cmd == "write_dcd_frame":
                out_dirs = msg.get("state_dirs", {})
                if shared_omm_topology is not None:
                    for wid, wstate in walkers.items():
                        if wid not in out_dirs:
                            continue
                        s_dir = Path(out_dirs[wid])
                        s_dir.mkdir(parents=True, exist_ok=True)
                        s_key = str(s_dir)
                        pfx = str(wstate["prefix"])
                        if s_key not in dcd_streams:
                            dcd_path = s_dir / f"{pfx}_traj.dcd"
                            ghost_path = s_dir / f"{pfx}_ghosts.txt"
                            ghost_path.unlink(missing_ok=True)
                            fh = dcd_path.open("wb")
                            dcd_obj = app.DCDFile(
                                fh,
                                shared_omm_topology,
                                float(TIMESTEP_FS) * unit.femtoseconds,
                                firstStep=0,
                                interval=max(1, int(md_steps_cfg) * max(1, int(dcd_stride_cfg))),
                            )
                            dcd_streams[s_key] = (fh, dcd_obj)
                        fh, dcd_obj = dcd_streams[s_key]
                        write_openmm_dcd_frame(
                            dcd_obj,
                            wstate["pos_nm"],
                            wstate["box_nm"],
                        )
                        fh.flush()
                        with (s_dir / f"{pfx}_ghosts.txt").open("a", encoding="utf-8") as gfh:
                            gfh.write(", ".join(str(x) for x in wstate["ghost_residues"]) + "\n")
                conn.send({"status": "dcd_written"})
            elif cmd == "finalize":
                for fh, _ in dcd_streams.values():
                    try:
                        fh.close()
                    except OSError:
                        pass
                dcd_streams.clear()
                out_dirs = msg.get("state_dirs", {})
                save_phys = bool(msg.get("save_final_frames", True))
                for wid, wstate in walkers.items():
                    if wid in out_dirs:
                        slot = slots[int(wstate["slot_idx"])]
                        context = slot["context"]
                        sampler = slot["sampler"]
                        context.setPositions(wstate["pos_nm"] * unit.nanometer)
                        context.setVelocities(
                            wstate["vel_nm_ps"] * (unit.nanometer / unit.picosecond)
                        )
                        sampler._set_water_state(context, states=wstate["water_state"], force=True)
                        slot["loaded_wid"] = wid
                        state_dir = Path(out_dirs[wid])
                        save_openmm_state_xml(
                            context,
                            state_dir / f"{wstate['prefix']}_final_state.xml",
                        )
                        if save_phys:
                            final_system = finalise_sampler_system(sampler, context)
                            save_physical_system(
                                final_system,
                                state_dir / f"{wstate['prefix']}-gci-final",
                            )
                conn.send({"status": "finalized"})
            elif cmd == "shutdown":
                for fh, _ in dcd_streams.values():
                    try:
                        fh.close()
                    except OSError:
                        pass
                dcd_streams.clear()
                for slot in slots:
                    cleanup = getattr(slot["sampler"], "_cleanup", None)
                    if callable(cleanup):
                        try:
                            cleanup()
                        except Exception:  # noqa: BLE001
                            pass
                conn.send({"status": "closed"})
                break
            else:
                raise ValueError(f"Unknown worker command {cmd!r}")
    except BaseException as exc:  # noqa: BLE001
        try:
            conn.send({"status": "error", "error": f"worker {worker_id}: {exc}"})
        except OSError:
            pass
    finally:
        for fh, _ in dcd_streams.values():
            try:
                fh.close()
            except OSError:
                pass
        for slot in slots:
            cleanup = getattr(slot.get("sampler"), "_cleanup", None)
            if callable(cleanup):
                try:
                    cleanup()
                except Exception:  # noqa: BLE001
                    pass
        conn.close()


class MultiprocessUniformLochBackend:
    """Spawn-based multiprocessing GPU worker pool holding uniform Loch + OpenMM."""

    def __init__(
        self,
        *,
        num_workers: int,
        devices: list[str],
        walker_specs: list[dict[str, Any]],
        md_steps: int,
        csbrt_dir: Path,
        max_active_contexts: int = 2,
        pressure_stride: int = 2,
    ) -> None:
        self._ctx = mp.get_context("spawn")
        self._md_steps = int(md_steps)
        n_workers = max(1, min(int(num_workers), len(walker_specs)))
        shards: list[list[dict[str, Any]]] = [[] for _ in range(n_workers)]
        for idx, spec in enumerate(walker_specs):
            shards[idx % n_workers].append(spec)

        self._workers: list[tuple[Any, Any]] = []
        self.worker_metadata: dict[str, Any] = {}
        self.last_thermo: dict[int, dict[str, float]] = {}
        for wid, shard in enumerate(shards):
            parent_conn, child_conn = self._ctx.Pipe()
            proc = self._ctx.Process(
                target=_uniform_worker_main,
                kwargs={
                    "conn": child_conn,
                    "worker_id": wid,
                    "device_id": devices[wid % len(devices)],
                    "worker_specs": shard,
                    "csbrt_dir_str": str(csbrt_dir),
                    "max_active_contexts": int(max_active_contexts),
                    "pressure_stride": int(pressure_stride),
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
            if not self.worker_metadata and reply.get("meta"):
                self.worker_metadata = dict(reply["meta"])
            del proc

    def step(self, walker_assignments: dict[int, float]) -> dict[int, Any]:
        for _, conn in self._workers:
            conn.send({
                "cmd": "step",
                "assignments": walker_assignments,
                "md_steps": self._md_steps,
            })
        combined: dict[int, Any] = {}
        thermo_combined: dict[int, dict[str, float]] = {}
        for _, conn in self._workers:
            reply = conn.recv()
            if reply.get("status") != "ok":
                raise RuntimeError(reply.get("error", "Worker failed during step"))
            combined.update(reply["results"])
            thermo_combined.update(reply.get("thermo", {}))
        self.last_thermo = thermo_combined
        return combined

    def write_state_frames(self, state_dirs: dict[int, Path]) -> None:
        payload = {wid: str(path) for wid, path in state_dirs.items()}
        for _, conn in self._workers:
            conn.send({"cmd": "write_dcd_frame", "state_dirs": payload})
        for _, conn in self._workers:
            reply = conn.recv()
            if reply.get("status") != "dcd_written":
                raise RuntimeError(reply.get("error", "Worker failed during DCD frame write"))

    def finalize_states(self, state_dirs: dict[int, Path], *, save_final_frames: bool = True) -> None:
        payload = {wid: str(path) for wid, path in state_dirs.items()}
        for _, conn in self._workers:
            conn.send({
                "cmd": "finalize",
                "state_dirs": payload,
                "save_final_frames": bool(save_final_frames),
            })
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


def summarize_thermo_series(values: np.ndarray, *, ga_mod: Any) -> tuple[float, float, float]:
    """Return (mean, split_half_drift_sd, chodera_neff) over a finite thermodynamic array."""
    arr = np.asarray(values, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return float("nan"), float("nan"), float("nan")
    n_tail = max(2, int(round(arr.size * 0.5)))
    tail = arr[-n_tail:]
    mean_v = float(np.mean(tail))
    drift_v = float(ga_mod.split_half_drift_sd(tail)) if tail.size >= 4 else 0.0
    if not math.isfinite(drift_v):
        drift_v = 0.0
    _, _, neff_v = ga_mod.detect_chodera_equilibration(arr)
    return mean_v, drift_v, float(neff_v)


def run_single_d1_uniform_gci_task(
    *,
    task_row: dict[str, str],
    prmtop_path: Path,
    rst7_path: Path,
    output_dir: Path,
    csbrt_dir: Path,
    out_receipt: Path,
    gres_gpu: int = 1,
    k_packed: int = 4,
    max_active_contexts: int = 2,
    save_final_frames: bool = True,
    dcd_stride: int = 0,
    pressure_stride: int = 2,
    override_b_schedule: Sequence[float] | None = None,
    override_cycles: int | None = None,
    override_attempts: int | None = None,
    override_md_steps: int | None = None,
    override_swaps_per_cycle: int | None = None,
) -> dict[str, Any]:
    """Execute one coupled 44-window 320-cycle uniform Loch GCI REX task and emit its receipt."""
    _ensure_csbrt_on_path(csbrt_dir)

    import loch  # noqa: F401, PLC0415
    import sire as sr  # noqa: PLC0415
    import sire.system  # noqa: F401, PLC0415

    import csbrt.gci_analyse as ga  # noqa: PLC0415
    from csbrt.ev71_loch_common import (  # noqa: PLC0415
        TEMPERATURE_K as LOCH_TEMPERATURE_K,
        save_system,
        validate_output_prefix,
        validate_physical_water_topology,
        validate_single_ligand,
    )
    from csbrt.gci_common import (  # noqa: PLC0415
        add_dummy_atom,
        kt_kcal_per_mol,
        mu_from_target_b,
        sphere_volume_angstrom3,
        validate_dummy_atom,
        validate_reference_selection,
        validate_sphere_environment,
        validate_sphere_fits_box,
    )
    from csbrt.gci_rex import (  # noqa: PLC0415
        GCI_DUMMY_ATOMNAME,
        GCI_DUMMY_RESNAME,
        GCI_DUMMY_RESNUM,
        GCI_STANDARD_VOLUME_ANGSTROM3,
        MU_HYDRATION_DEFAULT,
        TEMPERATURE_K,
        run_rex_protocol,
        validate_b_schedule,
    )
    from csbrt.pipeline_utils import implementation_signature, validate_recorded_outputs  # noqa: PLC0415

    started = time.time()
    tid = int(task_row["task_id"])
    task_uid = str(task_row["task_uid"])
    prefix = str(task_row["prefix"])
    validate_output_prefix(Path(prefix))

    prmtop = prmtop_path.resolve()
    rst7 = rst7_path.resolve()
    prm_sha = sha256_file(prmtop)
    rst_sha = sha256_file(rst7)
    exp_prm_sha = str(task_row.get("prmtop_sha256", "")).strip()
    exp_rst_sha = str(task_row.get("rst7_sha256", "")).strip()
    if exp_prm_sha and prm_sha != exp_prm_sha:
        raise RuntimeError(f"prmtop SHA-256 mismatch: {prm_sha} != {exp_prm_sha}")
    if exp_rst_sha and rst_sha != exp_rst_sha:
        raise RuntimeError(f"rst7 SHA-256 mismatch: {rst_sha} != {exp_rst_sha}")

    radius = float(task_row["radius"])
    min_clearance = float(task_row["min_clearance"])
    centre = [float(task_row["cx"]), float(task_row["cy"]), float(task_row["cz"])]
    delete_initial_waters = bool(int(task_row["delete_initial_waters"]))
    boundary_mode = str(task_row["boundary_mode"])
    if boundary_mode != "permeable":
        raise ValueError(f"D1 requires boundary_mode='permeable', got {boundary_mode!r}")

    proposal_mode = str(task_row.get("proposal_mode", "uniform"))
    if proposal_mode != "uniform":
        raise ValueError(f"D1 requires proposal_mode='uniform', got {proposal_mode!r}")
    fix_n0_hastings = bool(int(task_row.get("fix_n0_hastings", 1)))
    if not fix_n0_hastings:
        raise ValueError("D1 requires fix_n0_hastings=True")

    num_ghosts = int(task_row["num_ghosts"])
    cycles = int(override_cycles if override_cycles is not None else task_row["cycles"])
    attempts = int(override_attempts if override_attempts is not None else task_row["attempts"])
    md_steps = int(override_md_steps if override_md_steps is not None else task_row["md_steps"])
    swaps_per_cycle = int(
        override_swaps_per_cycle if override_swaps_per_cycle is not None else task_row["swaps_per_cycle"]
    )
    base_seed = int(task_row["seed"])

    b_values = validate_b_schedule(
        list(override_b_schedule)
        if override_b_schedule is not None
        else [float(x) for x in str(task_row["b_schedule_str"]).split() if x]
    )

    random.seed(base_seed)
    np.random.seed(base_seed & 0x7FFFFFFF)

    out_dir = output_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    equilibrated = sr.load(str(prmtop), str(rst7))
    input_audit = validate_physical_water_topology(equilibrated, label="D1 uniform GCI REX input")
    validate_single_ligand(equilibrated, "LIG")
    lig_atoms = equilibrated["resname LIG"].atoms()
    ligand_charge_e = round(sum(float(a.property("charge").value()) for a in lig_atoms), 6)
    prot_sel = equilibrated["not water and not resname DUM"]
    n_protein_atoms = int(len(prot_sel.atoms()))

    system, dummy_index, reference = add_dummy_atom(
        equilibrated,
        centre,
        resname=GCI_DUMMY_RESNAME,
        atomname=GCI_DUMMY_ATOMNAME,
        resnum=GCI_DUMMY_RESNUM,
    )
    validate_dummy_atom(
        system,
        centre=centre,
        resname=GCI_DUMMY_RESNAME,
        atomname=GCI_DUMMY_ATOMNAME,
        label="D1 uniform GCI REX dummy atom",
    )
    validate_sphere_fits_box(system, radius)
    validate_sphere_environment(
        system,
        reference,
        radius,
        min_solute_clearance_angstrom=min_clearance,
        max_solute_distance_angstrom=None,
        require_waters_in_sphere=0,
    )
    validate_reference_selection(system, reference)

    shared_paths = save_system(system, out_dir / f"{prefix}-rex-base")
    del equilibrated, system
    gc.collect()

    temp_k = float(LOCH_TEMPERATURE_K)
    if abs(float(TEMPERATURE_K) - temp_k) > 1.0e-9:
        raise RuntimeError("Temperature constant mismatch")

    ss_top = np.random.SeedSequence(base_seed)
    walker_seeds = [
        max(1, int(v & np.uint32(0x7FFFFFFF)))
        for v in ss_top.generate_state(len(b_values) + 1, dtype=np.uint32)
    ]
    rex_seed = walker_seeds.pop()
    std_vol = GCI_STANDARD_VOLUME_ANGSTROM3

    walker_specs = []
    for wid, target_b in enumerate(b_values):
        mu_k = mu_from_target_b(
            target_b,
            radius_angstrom=radius,
            standard_volume_angstrom3=std_vol,
            adams_shift=0.0,
            temperature_K=temp_k,
        )
        walker_specs.append({
            "walker_id": wid,
            "walker_dir": str(out_dir / "walkers" / f"walker_{wid:02d}"),
            "output_dir": str(out_dir),
            "prmtop": str(shared_paths["prmtop"]),
            "rst7": str(shared_paths["rst7"]),
            "prefix": prefix,
            "target_b": target_b,
            "mu": mu_k,
            "radius": radius,
            "standard_volume": std_vol,
            "adams_shift": 0.0,
            "num_ghosts": num_ghosts,
            "attempts": attempts,
            "md_steps": md_steps,
            "batch_size": 50,
            "seed": walker_seeds[wid],
            "ligand_resname": "LIG",
            "gcmc_platform": "cuda",
            "md_platform": "cuda",
            "precision": "mixed",
            "reference": reference,
            "dummy_index": dummy_index,
            "input_waters": int(input_audit["water_molecules"]),
            "delete_initial_waters": delete_initial_waters,
            "boundary_mode": boundary_mode,
            "backbone_k_kj_mol_nm2": 100.0,
            "dcd_stride": int(dcd_stride),
            "sphere_centre": centre,
            "proposal_mode": "uniform",
            "fix_n0_hastings": True,
        })

    backend = MultiprocessUniformLochBackend(
        num_workers=1,
        devices=["0"],
        walker_specs=walker_specs,
        md_steps=md_steps,
        csbrt_dir=csbrt_dir,
        max_active_contexts=max_active_contexts,
        pressure_stride=pressure_stride,
    )

    impl = implementation_signature(
        sources={
            "run_d1_uniform_gci_rex.py": Path(__file__),
            "gci_rex.py": csbrt_dir / "gci_rex.py",
            "ev71_loch_common.py": csbrt_dir / "ev71_loch_common.py",
        },
        distributions=("numpy", "loch", "openmm"),
        modules=("numpy",),
    )

    shared_metadata = {
        "input_prmtop_sha256": prm_sha,
        "input_rst7_sha256": rst_sha,
        "seed": base_seed,
        "delete_initial_waters": delete_initial_waters,
        "boundary_mode": boundary_mode,
        "proposal_mode": "uniform",
        "fix_n0_hastings": True,
        "allow_pure_solvent": False,
        "min_solute_clearance": min_clearance,
        "ligand_net_charge_e": ligand_charge_e,
        "n_protein_atoms": n_protein_atoms,
        "gres_gpu": int(gres_gpu),
        "k_packed": int(k_packed),
        "radius_angstrom": radius,
        "sphere_volume_angstrom3": sphere_volume_angstrom3(radius),
        "standard_volume_angstrom3": std_vol,
        "adams_shift": 0.0,
        "bulk_sampling_probability": 0.0,
        "temperature_K": temp_k,
        "sphere_centre_angstrom": centre,
        "dummy_resname": GCI_DUMMY_RESNAME,
        "dummy_atomname": GCI_DUMMY_ATOMNAME,
        "dummy_resnum": int(GCI_DUMMY_RESNUM),
        "dummy_atom_index": dummy_index,
        "reference": reference,
        "num_ghost_waters": num_ghosts,
        "cycles": cycles,
        "attempts_per_cycle": attempts,
        "md_steps_per_cycle": md_steps,
        "implementation": impl,
        **backend.worker_metadata,
    }

    b_to_state = {round(float(b_val), 8): idx for idx, b_val in enumerate(b_values)}
    thermo_files: list[Any] = []
    thermo_writers: list[Any] = []
    for k in range(len(b_values)):
        wdir = out_dir / f"window_{k:02d}"
        wdir.mkdir(parents=True, exist_ok=True)
        fh_th = (wdir / f"{prefix}_thermo.csv").open("w", newline="", encoding="utf-8")
        wr_th = csv.DictWriter(fh_th, fieldnames=THERMO_CSV_COLUMNS, lineterminator="\n")
        wr_th.writeheader()
        fh_th.flush()
        thermo_files.append(fh_th)
        thermo_writers.append(wr_th)

    cycle_idx_box = [0]

    def tracked_step_fn(assignments: dict[int, float]) -> dict[int, Any]:
        cycle_idx_box[0] += 1
        cyc = cycle_idx_box[0]
        obs = backend.step(assignments)
        for wid, target_b in assignments.items():
            state_k = b_to_state[round(float(target_b), 8)]
            th = backend.last_thermo[wid]
            thermo_writers[state_k].writerow({
                "cycle": cyc,
                "walker_id": wid,
                "Potential Energy (kJ/mole)": f"{th['pot_kj_mol']:.4f}",
                "Kinetic Energy (kJ/mole)": f"{th['kin_kj_mol']:.4f}",
                "Temperature (K)": f"{th['temperature_K']:.4f}",
                "Box Volume (nm^3)": f"{th['volume_nm3']:.6f}",
                "Density (g/mL)": f"{th['density_g_cm3']:.6f}",
                "Pressure (bar)": (
                    f"{th['pressure_bar']:.4f}" if math.isfinite(th["pressure_bar"]) else "NaN"
                ),
            })
            thermo_files[state_k].flush()
        return obs

    try:
        rex_sum = run_rex_protocol(
            output_dir=out_dir,
            prefix=prefix,
            b_values=b_values,
            step_fn=tracked_step_fn,
            cycles=cycles,
            attempts=attempts,
            md_steps=md_steps,
            rex_seed=rex_seed,
            walker_seeds=walker_seeds,
            shared_metadata=shared_metadata,
            swap_interval=1,
            swaps_per_cycle=swaps_per_cycle,
            checkpoint_interval=10,
            kt_kcal_per_mol_val=kt_kcal_per_mol(temp_k),
            mu_hydration=MU_HYDRATION_DEFAULT,
            signature_base={
                "input_prmtop_sha256": prm_sha,
                "input_rst7_sha256": rst_sha,
                "delete_initial_waters": delete_initial_waters,
                "boundary_mode": boundary_mode,
                "proposal_mode": "uniform",
                "fix_n0_hastings": True,
                "implementation": impl,
            },
            finalize_fn=(
                lambda sdirs: backend.finalize_states(sdirs, save_final_frames=save_final_frames)
            ),
            dcd_stride=int(dcd_stride),
            write_dcd_fn=(backend.write_state_frames if int(dcd_stride) >= 1 else None),
        )
    finally:
        for fh_th in thermo_files:
            try:
                fh_th.close()
            except OSError:
                pass
        backend.close()

    windows = ga.read_windows(out_dir, prefix)
    ga.require_consistent_windows(windows)
    n_win = len(windows)
    b_arr = np.asarray([float(w["metadata"]["target_b"]) for w in windows], dtype=float)
    kt = float(windows[0]["metadata"]["kt_kcal_per_mol"])
    b_eq = float(windows[0]["metadata"]["equilibrium_b"])
    n_tail = max(2, int(round(cycles * 0.5)))

    occ_by_state: list[np.ndarray] = []
    mean_n_curve: list[float] = []
    split_drifts: list[float] = []
    chodera_neffs: list[float] = []
    n_xmls_ok = 0
    n_final_pdb_ok = 0
    n_thermo_ok = 0
    window_csv_sha256: dict[str, str] = {}
    window_json_sha256: dict[str, str] = {}
    window_thermo_csv_sha256: dict[str, str] = {}

    pot_means: list[float] = []
    pot_drifts: list[float] = []
    pot_neffs: list[float] = []
    kin_means: list[float] = []
    temp_means: list[float] = []
    temp_drifts: list[float] = []
    temp_neffs: list[float] = []
    vol_means: list[float] = []
    vol_drifts: list[float] = []
    dens_means: list[float] = []
    dens_drifts: list[float] = []
    dens_neffs: list[float] = []
    pres_means: list[float] = []
    pres_drifts: list[float] = []
    pres_neffs: list[float] = []

    for w_idx, w in enumerate(windows):
        validate_recorded_outputs(w["directory"] / "gci_window.complete.json")
        wdir = out_dir / f"window_{w_idx:02d}"
        tcsv = wdir / f"{prefix}_titration.csv"
        tjson = wdir / f"{prefix}_titration.json"
        thcsv = wdir / f"{prefix}_thermo.csv"
        window_csv_sha256[f"window_{w_idx:02d}"] = sha256_file(tcsv)
        window_json_sha256[f"window_{w_idx:02d}"] = sha256_file(tjson)

        if thcsv.is_file() and thcsv.stat().st_size > 0:
            window_thermo_csv_sha256[f"window_{w_idx:02d}"] = sha256_file(thcsv)
            with thcsv.open(newline="", encoding="utf-8") as fh_r:
                th_rows = list(csv.DictReader(fh_r))
            if len(th_rows) == cycles:
                n_thermo_ok += 1
            pot_kcal_arr = np.array(
                [float(r["Potential Energy (kJ/mole)"]) / KJ_PER_KCAL for r in th_rows],
                dtype=np.float64,
            )
            kin_kcal_arr = np.array(
                [float(r["Kinetic Energy (kJ/mole)"]) / KJ_PER_KCAL for r in th_rows],
                dtype=np.float64,
            )
            temp_arr = np.array([float(r["Temperature (K)"]) for r in th_rows], dtype=np.float64)
            vol_arr = np.array([float(r["Box Volume (nm^3)"]) for r in th_rows], dtype=np.float64)
            dens_arr = np.array([float(r["Density (g/mL)"]) for r in th_rows], dtype=np.float64)
            pres_arr = np.array([float(r["Pressure (bar)"]) for r in th_rows], dtype=np.float64)

            pm, pd, pn = summarize_thermo_series(pot_kcal_arr, ga_mod=ga)
            km, _, _ = summarize_thermo_series(kin_kcal_arr, ga_mod=ga)
            tm, td, tn = summarize_thermo_series(temp_arr, ga_mod=ga)
            vm, vd, _ = summarize_thermo_series(vol_arr, ga_mod=ga)
            dm, dd, dn = summarize_thermo_series(dens_arr, ga_mod=ga)
            prm, prd, prn = summarize_thermo_series(pres_arr, ga_mod=ga)
            pot_means.append(pm)
            pot_drifts.append(pd)
            pot_neffs.append(pn)
            kin_means.append(km)
            temp_means.append(tm)
            temp_drifts.append(td)
            temp_neffs.append(tn)
            vol_means.append(vm)
            vol_drifts.append(vd)
            dens_means.append(dm)
            dens_drifts.append(dd)
            dens_neffs.append(dn)
            if math.isfinite(prm):
                pres_means.append(prm)
                pres_drifts.append(prd)
                pres_neffs.append(prn)

        xml_file = wdir / f"{prefix}_final_state.xml"
        if xml_file.is_file() and xml_file.stat().st_size >= 500:
            n_xmls_ok += 1
        final_pdb = wdir / f"{prefix}-gci-final.pdb"
        if final_pdb.is_file() and final_pdb.stat().st_size >= 500:
            n_final_pdb_ok += 1

        full_n = np.asarray(w["occupancy"], dtype=np.float64)
        tail_n = full_n[-n_tail:]
        occ_by_state.append(tail_n)
        mean_n_curve.append(round(float(np.mean(tail_n)), 4))
        d_val = ga.split_half_drift_sd(tail_n)
        if math.isfinite(d_val):
            split_drifts.append(float(d_val))
        _, _, neff_c = ga.detect_chodera_equilibration(full_n)
        chodera_neffs.append(float(neff_c))

    raw_means = np.asarray(mean_n_curve, dtype=float)
    iso_means = ga.isotonic_non_decreasing(raw_means)
    grand_res = ga.compute_grand_potential_dg(b_arr, iso_means, kt, b_eq)
    n_eq_fit = float(np.interp(b_eq, b_arr, iso_means))
    max_n_eval = max(1, int(round(n_eq_fit)) + 1)
    ross17_vals = [
        ga.compute_df_bind_ross2017(n_k, b_arr, iso_means, kt, b_eq)[0]
        for n_k in range(0, max_n_eval + 1)
    ]
    dg_ross2017 = float(min(ross17_vals))
    bar_res = compute_grand_canonical_bar(b_arr, occ_by_state, kt, b_eq)
    mbar_res = ga.compute_grand_canonical_mbar(b_arr, occ_by_state, kt, b_eq)

    wall_s = round(time.time() - started, 3)
    eff_gres = max(1, int(gres_gpu))
    eff_k = max(1, int(k_packed))
    gpu_hours = round((wall_s * float(eff_gres)) / (3600.0 * float(eff_k)), 6)
    window_ns = round((cycles * md_steps * 0.002) / 1000.0, 4)
    aggregate_ns = round(window_ns * n_win, 4)

    gcmc_att_tot = int(rex_sum.get("gcmc_moves_attempted_total", n_win * cycles * attempts))
    gcmc_acc_tot = int(rex_sum.get("gcmc_moves_accepted_total", 0))
    gcmc_acc_prod = int(rex_sum.get("gcmc_moves_accepted_production_total", 0))
    acc_pct_total = round(100.0 * float(gcmc_acc_tot) / max(1, gcmc_att_tot), 6)

    receipt = {
        "stage": "d1_uniform_gci_rex_task",
        "status": "completed",
        "written_utc": datetime.now(timezone.utc).isoformat(),
        "hostname": os.uname().nodename,
        "task_id": tid,
        "pack_id": int(task_row.get("pack_id", tid // 4)),
        "task_uid": task_uid,
        "prefix": prefix,
        "system_id": str(task_row["system_id"]),
        "init_state": str(task_row["init_state"]),
        "seed_id": str(task_row["seed_id"]),
        "delete_initial_waters": delete_initial_waters,
        "boundary_mode": boundary_mode,
        "proposal_mode": "uniform",
        "fix_n0_hastings": True,
        "sphere_centre_angstrom": centre,
        "radius_angstrom": radius,
        "seed": base_seed,
        "input_prmtop_sha256": prm_sha,
        "input_rst7_sha256": rst_sha,
        "num_windows": n_win,
        "cycles": cycles,
        "attempts_per_cycle": attempts,
        "md_steps_per_cycle": md_steps,
        "swaps_per_cycle": swaps_per_cycle,
        "window_sampling_ns": window_ns,
        "window_ns": window_ns,
        "aggregate_md_ns": aggregate_ns,
        "num_ghost_waters": num_ghosts,
        "equilibrium_b": round(b_eq, 6),
        "b_schedule": [float(v) for v in b_arr],
        "mean_n_curve": mean_n_curve,
        "n_windows_xml_ok": n_xmls_ok,
        "n_windows_final_pdb_ok": n_final_pdb_ok,
        "n_windows_thermo_ok": n_thermo_ok,
        "outer_bulk_violations": int(rex_sum.get("outer_bulk_violations", 0)),
        "minimum_ghost_pool_overall": int(rex_sum.get("minimum_ghost_pool_overall", 0)),
        "overall_swap_acceptance_rate": round(float(rex_sum.get("overall_swap_acceptance_rate", 0.0)), 6),
        "min_pair_swap_acceptance_rate": round(float(rex_sum.get("min_pair_swap_acceptance_rate", 0.0)), 6),
        "state_graph_connected": bool(rex_sum.get("state_graph_connected", False)),
        "gcmc_moves_attempted_total": gcmc_att_tot,
        "gcmc_moves_accepted_total": gcmc_acc_tot,
        "gcmc_moves_accepted_production_total": gcmc_acc_prod,
        "gcmc_acceptance_pct_total": acc_pct_total,
        "min_adjacent_bhattacharyya_overlap": round(float(mbar_res["min_adjacent_bhattacharyya_overlap"]), 6),
        "min_adjacent_mbar_overlap": round(float(mbar_res["min_adjacent_mbar_overlap"]), 6),
        "mean_split_half_drift_sd": round(float(np.mean(split_drifts)) if split_drifts else 0.0, 5),
        "mean_chodera_neff": round(float(np.mean(chodera_neffs)) if chodera_neffs else 1.0, 3),
        "n_equil_mbar_waters": round(float(mbar_res["n_equil_mbar"]), 4),
        "dg_grand_kcal_mol": round(float(grand_res["dg_grand_kcal_mol"]), 5),
        "dg_ross2017_kcal_mol": round(dg_ross2017, 5),
        "dg_bar_kcal_mol": round(float(bar_res["dg_bar_kcal_mol"]), 5),
        "dg_bar_se_kcal_mol": round(float(bar_res["dg_bar_se_kcal_mol"]), 5),
        "dg_mbar_kcal_mol": round(float(mbar_res["dg_mbar_kcal_mol"]), 5),
        "dg_mbar_se_kcal_mol": (
            round(float(mbar_res["dg_mbar_se_kcal_mol"]), 5)
            if math.isfinite(float(mbar_res["dg_mbar_se_kcal_mol"]))
            else 0.0
        ),
        "thermo_pot_energy_mean_kcal_mol": round(float(np.mean(pot_means)), 3),
        "thermo_pot_energy_drift_sd": round(float(np.mean(pot_drifts)), 5),
        "thermo_pot_energy_neff": round(float(np.mean(pot_neffs)), 3),
        "thermo_kin_energy_mean_kcal_mol": round(float(np.mean(kin_means)), 3),
        "thermo_temperature_mean_K": round(float(np.mean(temp_means)), 4),
        "thermo_temperature_drift_sd": round(float(np.mean(temp_drifts)), 5),
        "thermo_temperature_neff": round(float(np.mean(temp_neffs)), 3),
        "thermo_volume_mean_nm3": round(float(np.mean(vol_means)), 5),
        "thermo_volume_drift_sd": round(float(np.mean(vol_drifts)), 5),
        "thermo_density_mean_g_cm3": round(float(np.mean(dens_means)), 5),
        "thermo_density_drift_sd": round(float(np.mean(dens_drifts)), 5),
        "thermo_density_neff": round(float(np.mean(dens_neffs)), 3),
        "thermo_pressure_mean_bar": round(float(np.mean(pres_means)) if pres_means else 0.0, 3),
        "thermo_pressure_drift_sd": round(float(np.mean(pres_drifts)) if pres_drifts else 0.0, 5),
        "thermo_pressure_neff": round(float(np.mean(pres_neffs)) if pres_neffs else 1.0, 3),
        "window_csv_sha256": window_csv_sha256,
        "window_json_sha256": window_json_sha256,
        "window_thermo_csv_sha256": window_thermo_csv_sha256,
        "run_dir": str(out_dir),
        "gres_gpu": eff_gres,
        "k_packed": eff_k,
        "wall_seconds": wall_s,
        "gpu_hours": gpu_hours,
    }
    write_json_atomic(out_receipt, receipt)
    return receipt


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--task-id", type=int, required=True)
    ap.add_argument("--tasks-tsv", type=Path, required=True)
    ap.add_argument("--prmtop", type=Path, default=None)
    ap.add_argument("--rst7", type=Path, default=None)
    ap.add_argument("--output-dir", type=Path, default=None)
    ap.add_argument("--csbrt-dir", type=Path, required=True)
    ap.add_argument("--out-receipt", type=Path, required=True)
    ap.add_argument("--gres-gpu", type=int, default=1)
    ap.add_argument("--k-packed", type=int, default=4)
    ap.add_argument("--max-active-contexts", type=int, default=2)
    ap.add_argument("--dcd-stride", type=int, default=0)
    ap.add_argument("--pressure-stride", type=int, default=2)
    ap.add_argument("--no-save-final-frames", action="store_true")
    ap.add_argument("--slice-windows", type=int, default=None)
    ap.add_argument("--slice-cycles", type=int, default=None)
    ap.add_argument("--slice-attempts", type=int, default=None)
    ap.add_argument("--slice-md-steps", type=int, default=None)
    ap.add_argument("--slice-swaps", type=int, default=None)
    args = ap.parse_args(argv)

    rows = list(csv.DictReader(args.tasks_tsv.open(newline="", encoding="utf-8"), delimiter="\t"))
    match = next((r for r in rows if int(r["task_id"]) == int(args.task_id)), None)
    if match is None:
        raise RuntimeError(f"task_id={args.task_id} not found in {args.tasks_tsv}")

    prmtop_use = args.prmtop if args.prmtop is not None else Path(match["remote_prmtop"])
    rst7_use = args.rst7 if args.rst7 is not None else Path(match["remote_rst7"])
    outdir_use = args.output_dir if args.output_dir is not None else Path(match["remote_outdir"])

    slice_b = None
    if args.slice_windows is not None:
        full_b = [float(x) for x in match["b_schedule_str"].split() if x]
        n_w = int(args.slice_windows)
        if n_w < 2 or n_w > len(full_b):
            raise ValueError(f"--slice-windows must lie in [2, {len(full_b)}]")
        idx_pick = np.linspace(0, len(full_b) - 1, n_w, dtype=int)
        slice_b = [full_b[int(i)] for i in idx_pick]

    run_single_d1_uniform_gci_task(
        task_row=match,
        prmtop_path=prmtop_use,
        rst7_path=rst7_use,
        output_dir=outdir_use,
        csbrt_dir=args.csbrt_dir.resolve(),
        out_receipt=args.out_receipt.resolve(),
        gres_gpu=int(args.gres_gpu),
        k_packed=int(args.k_packed),
        max_active_contexts=int(args.max_active_contexts),
        save_final_frames=not bool(args.no_save_final_frames),
        dcd_stride=int(args.dcd_stride),
        pressure_stride=int(args.pressure_stride),
        override_b_schedule=slice_b,
        override_cycles=args.slice_cycles,
        override_attempts=args.slice_attempts,
        override_md_steps=args.slice_md_steps,
        override_swaps_per_cycle=args.slice_swaps,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
