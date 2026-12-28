"""Startup hook for OpenFE leg workers: deterministic OpenMM seeding plus per-iteration E/P/T/V/density logging."""

from __future__ import annotations

import csv
import math
import os
from pathlib import Path
import sys
from typing import Any

_CSBRT_DIR = str(Path(__file__).resolve().parents[4] / "csbrt" / "src" / "csbrt")
if not Path(_CSBRT_DIR).is_dir():
    _CSBRT_DIR = str(Path(__file__).resolve().parents[2] / "csbrt_src")
if Path(_CSBRT_DIR).is_dir() and _CSBRT_DIR not in sys.path:
    sys.path.insert(0, _CSBRT_DIR)

from seeding import activate_from_env  # noqa: E402

activate_from_env()

_KB_KJ_MOL_K = 0.00831446261815324
_KJ_MOL_NM3_TO_BAR = 16.6053906660
_DALTON_TO_G_ML_NM3 = 0.00166053906660


def _install_thermo_reporter() -> None:
    thermo_csv = os.environ.get("OPENFE_THERMO_CSV", "").strip()
    if not thermo_csv or "--_execute-worker" not in sys.argv:
        return
    try:
        from openmmtools.multistate.multistatesampler import MultiStateSampler
        import numpy as np
        import openmm
        from openmm import unit as omm_unit
    except Exception:
        return

    if getattr(MultiStateSampler, "_hsp90_thermo_hook_installed", False):
        return

    pressure_stride = max(1, int(os.environ.get("OPENFE_PRESSURE_STRIDE", "25")))
    orig_report = MultiStateSampler._report_iteration_items

    def _wrapped_report(self: Any) -> Any:
        out = orig_report(self)
        try:
            _record_iteration_thermo(self, Path(thermo_csv), pressure_stride, np, openmm, omm_unit)
        except Exception:
            pass
        return out

    MultiStateSampler._report_iteration_items = _wrapped_report
    MultiStateSampler._hsp90_thermo_hook_installed = True


def _init_thermo_cache(sampler: Any, csv_path: Path, np: Any, omm_unit: Any) -> dict[str, Any]:
    state0 = sampler._thermodynamic_states[0]
    sys0 = state0.system
    n_particles = sys0.getNumParticles()
    masses = np.array(
        [sys0.getParticleMass(i).value_in_unit(omm_unit.dalton) for i in range(n_particles)],
        dtype=np.float64,
    )
    total_mass_da = float(masses.sum())
    n_dof = max(1, 3 * n_particles - sys0.getNumConstraints() - 3)
    dt_ps = 0.0
    try:
        dt_ps = float(sampler._mcmc_moves[0].timestep.value_in_unit(omm_unit.picosecond)) * int(
            sampler._mcmc_moves[0].n_steps
        )
    except Exception:
        dt_ps = 1.0
    target_p_bar = 1.0
    try:
        if state0.pressure is not None:
            target_p_bar = float(state0.pressure.value_in_unit(omm_unit.bar))
    except Exception:
        target_p_bar = 1.0
    target_t_k = 298.15
    try:
        if state0.temperature is not None:
            target_t_k = float(state0.temperature.value_in_unit(omm_unit.kelvin))
    except Exception:
        target_t_k = 298.15

    csv_path.parent.mkdir(parents=True, exist_ok=True)
    header_needed = not csv_path.exists() or csv_path.stat().st_size == 0
    if header_needed:
        with csv_path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow([
                "iteration",
                "time_ps",
                "state0_replica",
                "state0_potential_kj_mol",
                "mean_potential_kj_mol",
                "kinetic_temperature_K",
                "box_volume_nm3",
                "density_g_ml",
                "virial_pressure_bar",
                "barostat_target_bar",
                "target_temperature_K",
            ])

    cache = {
        "masses": masses,
        "total_mass_da": total_mass_da,
        "n_dof": n_dof,
        "dt_ps": dt_ps,
        "target_p_bar": target_p_bar,
        "target_t_k": target_t_k,
        "mol_groups": None,
        "last_iter": -1,
    }
    sampler._hsp90_thermo_cache = cache
    return cache


def _virial_pressure_bar(
    sampler: Any,
    state0_idx: int,
    rep0: int,
    t_kin_k: float,
    vol_nm3: float,
    cache: dict[str, Any],
    np: Any,
    omm_unit: Any,
) -> float:
    tstate0 = sampler._thermodynamic_states[state0_idx]
    sstate0 = sampler._sampler_states[rep0]
    context, _ = sampler.energy_context_cache.get_context(tstate0)
    sstate0.apply_to_context(context, ignore_velocities=True)

    if cache["mol_groups"] is None:
        mols = context.getMolecules()
        masses = cache["masses"]
        groups = []
        for atom_tup in mols:
            idx = np.asarray(atom_tup, dtype=np.int64)
            m_sub = masses[idx]
            m_sum = float(m_sub.sum())
            if m_sum <= 0.0:
                w = np.full(len(idx), 1.0 / max(1, len(idx)), dtype=np.float64)
            else:
                w = m_sub / m_sum
            groups.append((idx, w))
        cache["mol_groups"] = groups

    groups = cache["mol_groups"]
    pos0 = context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(omm_unit.nanometer)
    box0 = context.getState().getPeriodicBoxVectors(asNumpy=True).value_in_unit(omm_unit.nanometer)
    eps = 1.0e-4

    def _eval_scaled(vol_factor: float) -> float:
        scale = vol_factor ** (1.0 / 3.0)
        pos_s = pos0.copy()
        dscale = scale - 1.0
        for idx, w in groups:
            com = (w[:, None] * pos0[idx]).sum(axis=0)
            pos_s[idx] += dscale * com[None, :]
        context.setPeriodicBoxVectors(*(box0 * scale))
        context.setPositions(pos_s)
        e_kj = float(context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(omm_unit.kilojoule_per_mole))
        return e_kj

    try:
        u_plus = _eval_scaled(1.0 + eps)
        u_minus = _eval_scaled(1.0 - eps)
    finally:
        context.setPeriodicBoxVectors(*box0)
        context.setPositions(pos0)

    du_dv_kj_nm3 = (u_plus - u_minus) / (2.0 * eps * vol_nm3)
    n_mol = float(len(groups))
    p_ideal_kj_nm3 = n_mol * _KB_KJ_MOL_K * t_kin_k / vol_nm3
    return (p_ideal_kj_nm3 - du_dv_kj_nm3) * _KJ_MOL_NM3_TO_BAR


def _record_iteration_thermo(
    sampler: Any,
    csv_path: Path,
    pressure_stride: int,
    np: Any,
    openmm: Any,
    omm_unit: Any,
) -> None:
    it = int(getattr(sampler, "_iteration", 0))
    cache = getattr(sampler, "_hsp90_thermo_cache", None)
    if cache is None:
        cache = _init_thermo_cache(sampler, csv_path, np, omm_unit)
    if it <= 0 or it <= int(cache["last_iter"]):
        return
    cache["last_iter"] = it

    rep_states = np.asarray(sampler._replica_thermodynamic_states, dtype=np.int64)
    matches = np.flatnonzero(rep_states == 0)
    rep0 = int(matches[0]) if len(matches) > 0 else 0
    state_idx_rep0 = int(rep_states[rep0])

    sstate0 = sampler._sampler_states[rep0]
    bvec = np.asarray(sstate0.box_vectors.value_in_unit(omm_unit.nanometer), dtype=np.float64)
    vol_nm3 = abs(float(np.dot(bvec[0], np.cross(bvec[1], bvec[2]))))
    density = cache["total_mass_da"] * _DALTON_TO_G_ML_NM3 / vol_nm3

    # Kinetic temperature from velocities of state-0 replica (1 Da * (nm/ps)^2 == 1 kJ/mol).
    t_kin_k = float("nan")
    vel = sstate0.velocities
    if vel is not None:
        v_nm_ps = np.asarray(vel.value_in_unit(omm_unit.nanometer / omm_unit.picosecond), dtype=np.float64)
        ke_kj = 0.5 * float(np.sum(cache["masses"][:, None] * (v_nm_ps ** 2)))
        t_kin_k = 2.0 * ke_kj / (float(cache["n_dof"]) * _KB_KJ_MOL_K)

    # Reduced potential u_k = beta * (U + P*V) is already stored in _energy_thermodynamic_states.
    kt_kj = _KB_KJ_MOL_K * cache["target_t_k"]
    pv_kj = cache["target_p_bar"] * vol_nm3 / _KJ_MOL_NM3_TO_BAR
    u_mat = np.asarray(sampler._energy_thermodynamic_states, dtype=np.float64)
    u_diag = np.array([u_mat[r, int(rep_states[r])] for r in range(len(rep_states))], dtype=np.float64)
    pot_diag_kj = u_diag * kt_kj - pv_kj
    state0_pot_kj = float(u_mat[rep0, state_idx_rep0] * kt_kj - pv_kj)
    mean_pot_kj = float(np.mean(pot_diag_kj))

    p_bar_str = ""
    if it == 1 or (it % pressure_stride == 0):
        try:
            p_val = _virial_pressure_bar(sampler, state_idx_rep0, rep0, t_kin_k, vol_nm3, cache, np, omm_unit)
            if math.isfinite(p_val):
                p_bar_str = f"{p_val:.4f}"
        except Exception:
            p_bar_str = ""

    with csv_path.open("a", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow([
            it,
            f"{it * cache['dt_ps']:.4f}",
            rep0,
            f"{state0_pot_kj:.4f}",
            f"{mean_pot_kj:.4f}",
            f"{t_kin_k:.4f}" if math.isfinite(t_kin_k) else "",
            f"{vol_nm3:.6f}",
            f"{density:.6f}",
            p_bar_str,
            f"{cache['target_p_bar']:.4f}",
            f"{cache['target_t_k']:.2f}",
        ])


_install_thermo_reporter()
