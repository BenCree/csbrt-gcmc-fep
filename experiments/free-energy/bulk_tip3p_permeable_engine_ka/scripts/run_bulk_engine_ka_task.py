#!/usr/bin/env python3
"""Single-task GCMC+MD runner for bulk_tip3p_permeable_engine_ka (`ACT31`, `P52`).

Executes one permeable `R = 8.0 A` sphere bulk TIP3P simulation (`30.0 x 30.0 x 30.0 A`
cuboidal box, `300.0 K`, `2.0 fs`, `220` ghost waters) on one of the three campaign GCMC
engine configurations:
1. `loch_12a_switch`: `loch.GCMCSampler` (`attach_n0_hastings_symmetry_wrapper` enabled,
   `cutoff_type="pme"`, `cutoff="12.0 A"`, OpenMM `UseSwitchingFunction=True`,
   `SwitchingDistance=10.0 A`, `UseDispersionCorrection=False`, `EwaldErrorTolerance=5e-4`).
2. `grand_10a_dispon`: `grand.samplers.StandardGCMCSphereSampler` (`10.0 A` PME cutoff,
   `UseSwitchingFunction=False`, explicit `sampler.custom_nb_force.setUseLongRangeCorrection(True)`
   to repair `grand/samplers.py:183-184` clobbering of dispersion correction; historical bench:
   two thousand instantaneous moves accepted eight, 0.4%).
3. `loch_7p5a_somd2`: `loch.GCMCSampler` (`attach_n0_hastings_symmetry_wrapper` enabled,
   `cutoff_type="pme"`, `cutoff="7.5 A"`, OpenMM `UseSwitchingFunction=False`,
   `UseDispersionCorrection=False`, `EwaldErrorTolerance=5e-4`).

Compatible with both Python 3.12 (`cry-loch-babel`) and Python 3.9 (`gcmc_holo`).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
from pathlib import Path
import socket
import sys
import time
from typing import Any, Sequence

import numpy as np


def _ips_statistical_inefficiency(x: np.ndarray) -> float:
    """Chodera (JCTC 2016) pairwise initial-positive-sequence statistical inefficiency g >= 1."""
    n = int(x.size)
    if n < 3:
        return 1.0
    centered = x - float(np.mean(x))
    var = float(np.dot(centered, centered)) / float(n)
    if var <= 1.0e-15 or not math.isfinite(var):
        return 1.0
    g = 1.0
    t = 1
    while t < n - 1:
        c1 = float(np.dot(centered[: n - t], centered[t:])) / (float(n - t) * var)
        c2 = (
            float(np.dot(centered[: n - (t + 1)], centered[t + 1 :])) / (float(n - t - 1) * var)
            if (t + 1) < n
            else 0.0
        )
        if (c1 + c2) <= 0.0:
            break
        g += 2.0 * c1 * (1.0 - float(t) / float(n))
        if (t + 1) < n:
            g += 2.0 * c2 * (1.0 - float(t + 1) / float(n))
        t += 2
    return max(1.0, float(g))


def detect_equilibration_capped(
    series: Sequence[float],
    *,
    min_discard: int,
    min_keep: int,
) -> dict[str, Any]:
    """Discard at least `min_discard` cycles, refine with Chodera N_eff maximization, and keep >= `min_keep` cycles."""
    arr = np.asarray(list(series), dtype=np.float64)
    n = int(arr.size)
    if n == 0:
        raise ValueError("Empty cycle series")
    min_d = max(0, min(int(min_discard), max(0, n - int(min_keep))))
    max_t0 = max(min_d, n - int(min_keep))

    best_t0 = min_d
    best_neff = -1.0
    best_g = 1.0
    for t0 in range(min_d, max_t0 + 1):
        sub = arr[t0:]
        if sub.size < 2:
            break
        g = _ips_statistical_inefficiency(sub)
        neff = float(sub.size) / g
        if neff > best_neff:
            best_neff = neff
            best_t0 = t0
            best_g = g

    kept = arr[best_t0:]
    half = max(1, int(kept.size) // 2)
    m1 = float(np.mean(kept[:half]))
    m2 = float(np.mean(kept[half:])) if int(kept.size) > half else m1
    sd_kept = float(np.std(kept, ddof=1)) if int(kept.size) > 1 else 0.0
    drift_sd = abs(m2 - m1) / sd_kept if sd_kept > 1.0e-12 else 0.0
    return {
        "equilibration_cycles_discarded": int(best_t0),
        "production_cycles_kept": int(kept.size),
        "statistical_inefficiency_g": float(best_g),
        "n_effective": float(best_neff if best_neff > 0.0 else kept.size),
        "mean_value": float(np.mean(kept)),
        "sd_value": sd_kept,
        "first_half_mean": m1,
        "second_half_mean": m2,
        "split_half_drift_sd": float(drift_sd),
    }


def count_active_waters_in_sphere(
    positions_A: np.ndarray,
    active_oxygen_indices: np.ndarray,
    centre_A: np.ndarray,
    box_diag_A: np.ndarray,
    radius_A: float,
) -> int:
    """Count active water oxygen atoms within minimum-image distance <= radius_A of centre_A."""
    if active_oxygen_indices.size == 0:
        return 0
    ox_xyz = positions_A[active_oxygen_indices]
    delta = ox_xyz - centre_A[None, :]
    delta -= box_diag_A[None, :] * np.round(delta / box_diag_A[None, :])
    dists = np.linalg.norm(delta, axis=1)
    return int(np.sum(dists <= float(radius_A)))


def atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def _extract_box_info_openmm(state: Any, unit_mod: Any) -> tuple[list[float], bool]:
    bvecs = state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit_mod.angstrom)
    bmat = np.asarray(bvecs, dtype=float)
    off_diag = [
        abs(float(bmat[0, 1])),
        abs(float(bmat[0, 2])),
        abs(float(bmat[1, 0])),
        abs(float(bmat[1, 2])),
        abs(float(bmat[2, 0])),
        abs(float(bmat[2, 1])),
    ]
    is_cuboidal = all(v < 1.0e-5 for v in off_diag)
    lengths = [float(bmat[0, 0]), float(bmat[1, 1]), float(bmat[2, 2])]
    return lengths, is_cuboidal


def _write_active_waters_pdb(
    out_pdb: Path,
    positions_A: np.ndarray,
    water_triplets: Sequence[tuple[int, int, int]],
    active_flags: Sequence[bool],
    box_lengths_A: Sequence[float],
) -> None:
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        f"CRYST1{box_lengths_A[0]:9.3f}{box_lengths_A[1]:9.3f}{box_lengths_A[2]:9.3f}"
        "  90.00  90.00  90.00 P 1           1"
    ]
    atom_serial = 1
    res_serial = 1
    for (i_o, i_h1, i_h2), is_act in zip(water_triplets, active_flags):
        if not is_act:
            continue
        rnum = ((res_serial - 1) % 9999) + 1
        for aname, elem, aidx in (("O", "O", i_o), ("H1", "H", i_h1), ("H2", "H", i_h2)):
            x, y, z = positions_A[aidx]
            lines.append(
                f"ATOM  {((atom_serial - 1) % 99999) + 1:5d} {aname:<4s} HOH A{rnum:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}"
            )
            atom_serial += 1
        res_serial += 1
    lines.append("END")
    out_pdb.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _run_loch_task(
    *,
    row: dict[str, Any],
    prmtop_path: Path,
    rst7_path: Path,
    run_dir: Path,
    csbrt_dir: Path,
    platform: str,
    cycles: int,
    md_steps: int,
    attempts: int,
    CHK: Any,
) -> dict[str, Any]:
    import loch  # noqa: F401
    import openmm
    from openmm import unit
    import sire as sr
    import sire.system  # noqa: F401

    if str(csbrt_dir) not in sys.path:
        sys.path.insert(0, str(csbrt_dir))
    if str(csbrt_dir.parent) not in sys.path:
        sys.path.insert(0, str(csbrt_dir.parent))

    from ev71_loch_common import (  # noqa: E402
        EWALD_ERROR_TOLERANCE,
        FRICTION_PER_PS,
        attach_n0_hastings_symmetry_wrapper,
        randomise_velocities,
    )
    from gci_common import (  # noqa: E402
        assert_loch_adams_matches,
        dummy_selection,
        ghost_pool_size,
        validate_dummy_atom,
        validate_dummy_particle,
        validate_reference_selection,
        validate_sphere_fits_box,
    )

    engine = str(row["engine"])
    condition = str(row["condition"])
    seed = int(row["seed"])
    mu_ex = float(row["mu_ex_kcal_mol"])
    radius_A = float(row["radius_A"])
    num_ghosts = int(row["num_ghost_waters"])
    centre_A = np.array([float(row["cx"]), float(row["cy"]), float(row["cz"])], dtype=float)

    espec = CHK.ENGINE_SPECS[engine]
    cutoff_A = float(espec["cutoff_A"])
    use_switch = bool(espec["use_switching"])
    switch_A = float(espec["switch_distance_A"]) if use_switch else 0.0

    system = sr.load(str(prmtop_path), str(rst7_path))
    ref = dummy_selection()
    dum_info = validate_dummy_atom(system, centre=centre_A.tolist(), label=str(row["task_uid"]))
    validate_sphere_fits_box(system, radius_A)
    validate_reference_selection(system, ref)

    batch_size = min(250, int(attempts))
    loch_plat = "cuda" if platform.lower() == "cuda" else "opencl"
    sampler_kwargs: dict[str, Any] = {
        "system": system,
        "reference": ref,
        "radius": f"{radius_A:g} A",
        "cutoff_type": "pme",
        "cutoff": f"{cutoff_A:g} A",
        "excess_chemical_potential": f"{mu_ex:g} kcal/mol",
        "standard_volume": f"{CHK.STANDARD_VOLUME_A3:g} A^3",
        "temperature": f"{CHK.TEMPERATURE_K:g} K",
        "num_ghost_waters": num_ghosts,
        "batch_size": batch_size,
        "num_attempts": int(attempts),
        "adams_shift": 0.0,
        "bulk_sampling_probability": 0.0,
        "platform": loch_plat,
        "seed": seed,
        "log_file": str(run_dir / "loch_gcmc.log"),
        "ghost_file": str(run_dir / "loch_ghosts.txt"),
        "log_level": "info",
        "overwrite": True,
    }
    if loch_plat == "cuda":
        nvcc_bin = Path(sys.executable).with_name("nvcc")
        if nvcc_bin.is_file():
            sampler_kwargs["nvcc"] = str(nvcc_bin)

    sampler = loch.GCMCSampler(**sampler_kwargs)
    sampler = attach_n0_hastings_symmetry_wrapper(sampler, seed=seed, enabled=True)
    want_b = CHK.b_from_mu_pure(mu_ex, radius_A=radius_A)
    actual_b = assert_loch_adams_matches(sampler, want_b, tolerance=1.0e-4)

    dyn_kwargs: dict[str, Any] = {
        "integrator": "langevin_middle",
        "temperature": f"{CHK.TEMPERATURE_K:g} K",
        "pressure": None,
        "cutoff_type": "pme",
        "cutoff": f"{cutoff_A:g} A",
        "constraint": "h_bonds",
        "timestep": "2.0 fs",
        "com_reset_frequency": 1,
        "platform": "cuda" if platform.lower() == "cuda" else "cpu",
        "save_frequency": 0,
        "map": {"friction": FRICTION_PER_PS / sr.units.picosecond},
    }
    if platform.lower() == "cuda":
        dyn_kwargs["precision"] = "mixed"

    dynamics = sampler.system().dynamics(**dyn_kwargs)
    context = dynamics.context()
    omm_sys = context.getSystem()

    nb_forces = [f for f in omm_sys.getForces() if isinstance(f, openmm.NonbondedForce)]
    if len(nb_forces) != 1:
        raise RuntimeError(f"Expected 1 OpenMM NonbondedForce, found {len(nb_forces)}")
    nb_force = nb_forces[0]
    nb_force.setCutoffDistance((cutoff_A * 0.1) * unit.nanometer)
    nb_force.setUseSwitchingFunction(use_switch)
    if use_switch:
        nb_force.setSwitchingDistance((switch_A * 0.1) * unit.nanometer)
    nb_force.setUseDispersionCorrection(False)
    nb_force.setEwaldErrorTolerance(EWALD_ERROR_TOLERANCE)
    context.reinitialize(preserveState=True)

    validate_dummy_particle(context, int(dum_info["atom_index"]))

    live_nb = {
        "pme_enabled": bool(nb_force.getNonbondedMethod() == openmm.NonbondedForce.PME),
        "cutoff_A": round(float(nb_force.getCutoffDistance().value_in_unit(unit.angstrom)), 6),
        "use_switching": bool(nb_force.getUseSwitchingFunction()),
        "switch_distance_A": (
            round(float(nb_force.getSwitchingDistance().value_in_unit(unit.angstrom)), 6)
            if nb_force.getUseSwitchingFunction()
            else None
        ),
        "effective_lj_dispersion_correction": bool(nb_force.getUseDispersionCorrection()),
        "ewald_error_tolerance": float(nb_force.getEwaldErrorTolerance()),
    }

    if condition == "empty_eq":
        sampler.delete_waters(context)

    randomise_velocities(context, seed + 1)

    water_ox_indices = np.asarray(getattr(sampler, "_water_indices"), dtype=int)
    water_triplets = [(int(i), int(i) + 1, int(i) + 2) for i in water_ox_indices]

    st0 = context.getState(getPositions=True, enforcePeriodicBox=True)
    box_lengths_A, box_is_cuboidal = _extract_box_info_openmm(st0, unit)
    box_diag_A = np.asarray(box_lengths_A, dtype=float)
    pos0_A = np.asarray(st0.getPositions(asNumpy=True).value_in_unit(unit.angstrom), dtype=float)
    wstate0 = sampler.water_state()
    act0 = water_ox_indices[wstate0 != 0]
    init_sphere_waters = count_active_waters_in_sphere(pos0_A, act0, centre_A, box_diag_A, radius_A)

    dof = max(1, 3 * omm_sys.getNumParticles() - omm_sys.getNumConstraints() - 6)
    integrator = context.getIntegrator()

    min_discard = max(1, int(round(0.40 * cycles)))
    min_keep = max(1, int(round(0.30 * cycles)))

    trace_rows: list[dict[str, Any]] = []
    sphere_series: list[int] = []
    temp_series: list[float] = []
    min_ghost_pool = ghost_pool_size(sampler)
    equil_acc_end = 0

    for cyc_idx in range(1, int(cycles) + 1):
        sampler.move(context)
        integrator.step(int(md_steps))
        sampler.write_ghost_residues()

        st = context.getState(getPositions=True, getEnergy=True, enforcePeriodicBox=True)
        pos_A = np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.angstrom), dtype=float)
        wstate = sampler.water_state()
        act_ox = water_ox_indices[wstate != 0]
        n_sph = count_active_waters_in_sphere(pos_A, act_ox, centre_A, box_diag_A, radius_A)
        n_tot_act = int(act_ox.size)
        g_pool = int(np.sum(wstate == 0))
        min_ghost_pool = min(min_ghost_pool, g_pool)

        pot_kcal = float(st.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole))
        kin_kj = float(st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole))
        temp_K = 2.0 * kin_kj / (float(dof) * 0.00831446261815324)

        acc_cum = int(sampler.num_accepted_moves())
        ins_cum = int(sampler.num_insertions())
        del_cum = int(sampler.num_deletions())
        if cyc_idx == min_discard:
            equil_acc_end = acc_cum

        sphere_series.append(n_sph)
        temp_series.append(temp_K)
        trace_rows.append({
            "cycle": cyc_idx,
            "md_steps_completed": cyc_idx * int(md_steps),
            "sphere_waters": n_sph,
            "total_active_waters": n_tot_act,
            "accepted_moves_cum": acc_cum,
            "insertions_cum": ins_cum,
            "deletions_cum": del_cum,
            "ghost_pool": g_pool,
            "potential_kcal_mol": round(pot_kcal, 4),
            "temperature_K": round(temp_K, 4),
        })

    st_fin = context.getState(getPositions=True, getVelocities=True, getEnergy=True, enforcePeriodicBox=True)
    final_xml = run_dir / "final_state.xml"
    final_xml.write_text(openmm.XmlSerializer.serialize(st_fin), encoding="utf-8")

    pos_fin_A = np.asarray(st_fin.getPositions(asNumpy=True).value_in_unit(unit.angstrom), dtype=float)
    wstate_fin = sampler.water_state()
    _write_active_waters_pdb(
        run_dir / "final_active_waters.pdb",
        pos_fin_A,
        water_triplets,
        [bool(int(s) != 0) for s in wstate_fin],
        box_lengths_A,
    )

    try:
        sampler._cleanup()
    except Exception:  # noqa: BLE001
        pass

    return {
        "adams_B": float(actual_b),
        "n0_hastings_symmetry_enabled": True,
        "live_nonbonded_readback": live_nb,
        "box_lengths_A": box_lengths_A,
        "box_is_cuboidal": box_is_cuboidal,
        "init_sphere_waters": int(init_sphere_waters),
        "sphere_series": sphere_series,
        "temp_series": temp_series,
        "trace_rows": trace_rows,
        "min_discard": min_discard,
        "min_keep": min_keep,
        "accepted_moves_total": int(sampler.num_accepted_moves()),
        "insertions_total": int(sampler.num_insertions()),
        "deletions_total": int(sampler.num_deletions()),
        "equil_accepted_moves": int(equil_acc_end),
        "minimum_ghost_pool": int(min_ghost_pool),
    }


def _run_grand_task(
    *,
    row: dict[str, Any],
    prmtop_path: Path,
    rst7_path: Path,
    run_dir: Path,
    platform: str,
    cycles: int,
    md_steps: int,
    attempts: int,
    CHK: Any,
) -> dict[str, Any]:
    import grand
    import openmm
    from openmm import app, unit

    condition = str(row["condition"])
    seed = int(row["seed"])
    mu_ex = float(row["mu_ex_kcal_mol"])
    radius_A = float(row["radius_A"])
    num_ghosts = int(row["num_ghost_waters"])
    centre_A = np.array([float(row["cx"]), float(row["cy"]), float(row["cz"])], dtype=float)
    centre_nm = 0.1 * centre_A

    # Seed NumPy global RNG used by grand.utils.add_ghosts and grand.samplers.StandardGCMCSphereSampler
    np.random.seed(seed)

    prm = app.AmberPrmtopFile(str(prmtop_path))
    inp = app.AmberInpcrdFile(str(rst7_path))
    if inp.boxVectors is None:
        raise RuntimeError(f"Missing periodic box vectors in {rst7_path}")

    for idx_c, ch in enumerate(prm.topology.chains()):
        cid = str(ch.id or "").strip()
        if len(cid) != 1 or not ("A" <= cid <= "Z"):
            ch.id = chr(65 + (idx_c % 25))
    for res in prm.topology.residues():
        if res.name in ("WAT", "HOH", "TIP3", "SOL", "T3P"):
            res.name = "HOH"
    prm.topology.setPeriodicBoxVectors(inp.boxVectors)

    top, pos, ghost_resids = grand.utils.add_ghosts(
        prm.topology,
        inp.positions,
        ff="tip3p",
        n=int(num_ghosts),
        pdb=str(run_dir / "grand_with_ghosts.pdb"),
    )
    top.setPeriodicBoxVectors(inp.boxVectors)

    ff = app.ForceField("amber14/tip3p.xml")
    sys_omm = ff.createSystem(
        top,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        ewaldErrorTolerance=5.0e-4,
    )

    pre_nb_disp = False
    for f in sys_omm.getForces():
        if f.__class__.__name__ == "NonbondedForce":
            f.setUseSwitchingFunction(False)
            f.setUseDispersionCorrection(True)
            pre_nb_disp = bool(f.getUseDispersionCorrection())

    centre_qty = centre_A * unit.angstrom
    sampler = grand.samplers.StandardGCMCSphereSampler(
        system=sys_omm,
        topology=top,
        temperature=CHK.TEMPERATURE_K * unit.kelvin,
        excessChemicalPotential=mu_ex * unit.kilocalories_per_mole,
        standardVolume=CHK.STANDARD_VOLUME_A3 * (unit.angstroms ** 3),
        sphereRadius=radius_A * unit.angstrom,
        sphereCentre=centre_qty,
        ghostFile=str(run_dir / "grand_ghosts.txt"),
        log=str(run_dir / "grand_gcmc.log"),
        overwrite=True,
    )

    # Repair grand 1.1.0 customiseForces() ordering defect (grand/samplers.py:183-184)
    # so the live CustomNonbondedForce carrying all LJ steric interactions applies analytical
    # long-range dispersion correction (UseDispersionCorrection = True).
    sampler.custom_nb_force.setUseLongRangeCorrection(True)

    # Count accepted insertions and deletions separately without altering grand RNG sequence
    ins_counter = [0]
    del_counter = [0]
    orig_ins = sampler.insertionMove
    orig_del = sampler.deletionMove

    def _counted_ins() -> None:
        prev = int(sampler.n_accepted)
        orig_ins()
        if int(sampler.n_accepted) > prev:
            ins_counter[0] += int(sampler.n_accepted) - prev

    def _counted_del() -> None:
        prev = int(sampler.n_accepted)
        orig_del()
        if int(sampler.n_accepted) > prev:
            del_counter[0] += int(sampler.n_accepted) - prev

    sampler.insertionMove = _counted_ins
    sampler.deletionMove = _counted_del

    integrator = openmm.LangevinMiddleIntegrator(
        CHK.TEMPERATURE_K * unit.kelvin,
        1.0 / unit.picosecond,
        0.002 * unit.picoseconds,
    )
    integrator.setRandomNumberSeed(seed + 1)

    if platform.lower() == "cuda":
        plat = openmm.Platform.getPlatformByName("CUDA")
        props: dict[str, str] = {"Precision": "mixed"}
    else:
        plat = openmm.Platform.getPlatformByName("CPU")
        props = {"Threads": str(os.environ.get("OPENMM_CPU_THREADS", "1"))}

    sim = app.Simulation(top, sys_omm, integrator, plat, props)
    sim.context.setPeriodicBoxVectors(*inp.boxVectors)
    sim.context.setPositions(pos)

    # Re-seed NumPy immediately before GCMC sampling so trial sequence depends strictly on seed
    np.random.seed(seed)
    sampler.initialise(sim.context, ghost_resids)
    if condition == "empty_eq":
        sampler.deleteWatersInGCMCSphere()

    # Minimise ghost-decoupled structure if needed? No: keep overfilled_eq 110 waters in place,
    # project rigid-water constraints, and draw thermal velocities after ghost decoupling.
    sim.context.applyConstraints(1.0e-6)
    sim.context.setVelocitiesToTemperature(float(CHK.TEMPERATURE_K) * unit.kelvin, int(seed) + 2)
    v_init = np.asarray(
        sim.context.getState(getVelocities=True).getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond),
        dtype=float,
    )
    if float(np.nanmax(np.abs(v_init))) > 100.0 or bool(np.isnan(v_init).any()):
        # Explicit Maxwell-Boltzmann draw with rigid-water COM/constraint projection fallback
        rng_v = np.random.default_rng(int(seed) + 2)
        masses_da = np.array(
            [sys_omm.getParticleMass(i).value_in_unit(unit.dalton) for i in range(sys_omm.getNumParticles())],
            dtype=float,
        )
        kt_kj = 0.00831446261815324 * float(CHK.TEMPERATURE_K)
        sigma_v = np.where(masses_da > 0.0, np.sqrt(kt_kj / np.maximum(masses_da, 1.0e-12)), 0.0)
        v_draw = rng_v.normal(0.0, 1.0, size=(sys_omm.getNumParticles(), 3)) * sigma_v[:, None]
        sim.context.setVelocities(v_draw * (unit.nanometer / unit.picosecond))
        sim.context.applyVelocityConstraints(1.0e-6)

    live_sys = sim.context.getSystem()
    nb_force = None
    cnb_force = None
    for f in live_sys.getForces():
        if f.__class__.__name__ == "NonbondedForce":
            nb_force = f
        elif f.__class__.__name__ == "CustomNonbondedForce":
            cnb_force = f
    if nb_force is None or cnb_force is None:
        raise RuntimeError("Missing NonbondedForce or CustomNonbondedForce in live grand Context")

    cnb_lrc = bool(cnb_force.getUseLongRangeCorrection())
    live_nb = {
        "pme_enabled": bool(nb_force.getNonbondedMethod() == openmm.NonbondedForce.PME),
        "cutoff_A": round(float(cnb_force.getCutoffDistance().value_in_unit(unit.angstrom)), 6),
        "nonbonded_elec_cutoff_A": round(float(nb_force.getCutoffDistance().value_in_unit(unit.angstrom)), 6),
        "use_switching": bool(cnb_force.getUseSwitchingFunction() or nb_force.getUseSwitchingFunction()),
        "switch_distance_A": None,
        "pre_sampler_nonbonded_dispersion_correction": pre_nb_disp,
        "post_sampler_nonbonded_dispersion_correction": bool(nb_force.getUseDispersionCorrection()),
        "custom_nb_long_range_correction": cnb_lrc,
        "effective_lj_dispersion_correction": cnb_lrc,
        "ewald_error_tolerance": float(nb_force.getEwaldErrorTolerance()),
    }

    resid_to_ox: dict[int, int] = {}
    water_triplets: list[tuple[int, int, int]] = []
    water_resid_order: list[int] = []
    for resid, res in enumerate(top.residues()):
        if res.name == "HOH":
            ats = list(res.atoms())
            ox = ats[0].index
            for a in ats:
                if a.element is not None and a.element.symbol == "O":
                    ox = a.index
                    break
            hs = [a.index for a in ats if a.index != ox]
            resid_to_ox[resid] = ox
            water_triplets.append((ox, hs[0], hs[1]))
            water_resid_order.append(resid)

    st0 = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
    box_lengths_A, box_is_cuboidal = _extract_box_info_openmm(st0, unit)
    box_diag_A = np.asarray(box_lengths_A, dtype=float)
    pos0_A = np.asarray(st0.getPositions(asNumpy=True).value_in_unit(unit.angstrom), dtype=float)
    g0_set = set(int(r) for r in sampler.getWaterStatusResids(0))
    act0 = np.array([ox for rid, ox in resid_to_ox.items() if rid not in g0_set], dtype=int)
    init_sphere_waters = count_active_waters_in_sphere(pos0_A, act0, centre_A, box_diag_A, radius_A)

    dof = max(1, 3 * live_sys.getNumParticles() - live_sys.getNumConstraints() - 3)
    min_discard = max(1, int(round(0.40 * cycles)))
    min_keep = max(1, int(round(0.30 * cycles)))

    trace_rows: list[dict[str, Any]] = []
    sphere_series: list[int] = []
    temp_series: list[float] = []
    min_ghost_pool = len(g0_set)
    equil_acc_end = 0

    for cyc_idx in range(1, int(cycles) + 1):
        sampler.move(sim.context, int(attempts))
        sim.step(int(md_steps))
        sampler.writeGhostWaterResids()

        g_set = set(int(r) for r in sampler.getWaterStatusResids(0))
        g_pool = len(g_set)
        min_ghost_pool = min(min_ghost_pool, g_pool)

        st = sim.context.getState(getPositions=True, getEnergy=True, enforcePeriodicBox=True)
        pos_A = np.asarray(st.getPositions(asNumpy=True).value_in_unit(unit.angstrom), dtype=float)
        act_ox = np.array([ox for rid, ox in resid_to_ox.items() if rid not in g_set], dtype=int)
        n_sph = count_active_waters_in_sphere(pos_A, act_ox, centre_A, box_diag_A, radius_A)
        n_tot_act = int(act_ox.size)

        pot_kcal = float(st.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole))
        kin_kj = float(st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole))
        temp_K = 2.0 * kin_kj / (float(dof) * 0.00831446261815324)

        acc_cum = int(sampler.n_accepted)
        if cyc_idx == min_discard:
            equil_acc_end = acc_cum

        sphere_series.append(n_sph)
        temp_series.append(temp_K)
        trace_rows.append({
            "cycle": cyc_idx,
            "md_steps_completed": cyc_idx * int(md_steps),
            "sphere_waters": n_sph,
            "total_active_waters": n_tot_act,
            "accepted_moves_cum": acc_cum,
            "insertions_cum": int(ins_counter[0]),
            "deletions_cum": int(del_counter[0]),
            "ghost_pool": g_pool,
            "potential_kcal_mol": round(pot_kcal, 4),
            "temperature_K": round(temp_K, 4),
        })

    st_fin = sim.context.getState(getPositions=True, getVelocities=True, getEnergy=True, enforcePeriodicBox=True)
    final_xml = run_dir / "final_state.xml"
    final_xml.write_text(openmm.XmlSerializer.serialize(st_fin), encoding="utf-8")

    pos_fin_A = np.asarray(st_fin.getPositions(asNumpy=True).value_in_unit(unit.angstrom), dtype=float)
    g_fin_set = set(int(r) for r in sampler.getWaterStatusResids(0))
    _write_active_waters_pdb(
        run_dir / "final_active_waters.pdb",
        pos_fin_A,
        water_triplets,
        [rid not in g_fin_set for rid in water_resid_order],
        box_lengths_A,
    )

    return {
        "adams_B": float(sampler.B),
        "n0_hastings_symmetry_enabled": False,
        "live_nonbonded_readback": live_nb,
        "box_lengths_A": box_lengths_A,
        "box_is_cuboidal": box_is_cuboidal,
        "init_sphere_waters": int(init_sphere_waters),
        "sphere_series": sphere_series,
        "temp_series": temp_series,
        "trace_rows": trace_rows,
        "min_discard": min_discard,
        "min_keep": min_keep,
        "accepted_moves_total": int(sampler.n_accepted),
        "insertions_total": int(ins_counter[0]),
        "deletions_total": int(del_counter[0]),
        "equil_accepted_moves": int(equil_acc_end),
        "minimum_ghost_pool": int(min_ghost_pool),
    }


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--task-id", type=int, required=True)
    ap.add_argument("--tasks-tsv", type=Path, required=True)
    ap.add_argument("--work-root", type=Path, required=True)
    ap.add_argument("--csbrt-dir", type=Path, required=True)
    ap.add_argument("--out-receipt", type=Path, required=True)
    ap.add_argument("--platform", choices=("cuda", "cpu"), default="cuda")
    ap.add_argument("--gres-gpu", type=int, default=1)
    ap.add_argument("--k-packed", type=int, default=4)
    ap.add_argument("--cpus-requested", type=int, default=4)
    ap.add_argument("--cycles-override", type=int, default=None)
    ap.add_argument("--md-steps-override", type=int, default=None)
    ap.add_argument("--attempts-override", type=int, default=None)
    args = ap.parse_args(argv)

    cluster_dir = args.tasks_tsv.resolve().parent
    if str(cluster_dir) not in sys.path:
        sys.path.insert(0, str(cluster_dir))
    import check_bulk_engine_ka as CHK  # noqa: E402

    with args.tasks_tsv.open(newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if int(r["task_id"]) == int(args.task_id)]
    if len(rows) != 1:
        raise RuntimeError(f"Expected 1 row for task_id={args.task_id} in {args.tasks_tsv}, found {len(rows)}")
    row = rows[0]

    work_root = args.work_root.resolve()
    prmtop_path = work_root / str(row["rel_prmtop"])
    rst7_path = work_root / str(row["rel_rst7"])
    run_dir = work_root / str(row["rel_outdir"])
    run_dir.mkdir(parents=True, exist_ok=True)

    prm_sha = CHK.sha256_file(prmtop_path)
    rst_sha = CHK.sha256_file(rst7_path)
    if prm_sha != str(row["prmtop_sha256"]):
        raise RuntimeError(f"Input prmtop SHA-256 mismatch on {prmtop_path}")
    if rst_sha != str(row["rst7_sha256"]):
        raise RuntimeError(f"Input rst7 SHA-256 mismatch on {rst7_path}")

    engine = str(row["engine"])
    condition = str(row["condition"])
    cycles = int(args.cycles_override) if args.cycles_override is not None else int(row["cycles"])
    md_steps = int(args.md_steps_override) if args.md_steps_override is not None else int(row["md_steps_per_cycle"])
    attempts = int(args.attempts_override) if args.attempts_override is not None else int(row["attempts_per_cycle"])

    t_start = time.time()
    if engine in ("loch_12a_switch", "loch_7p5a_somd2"):
        res = _run_loch_task(
            row=row,
            prmtop_path=prmtop_path,
            rst7_path=rst7_path,
            run_dir=run_dir,
            csbrt_dir=args.csbrt_dir.resolve(),
            platform=args.platform,
            cycles=cycles,
            md_steps=md_steps,
            attempts=attempts,
            CHK=CHK,
        )
    elif engine == "grand_10a_dispon":
        res = _run_grand_task(
            row=row,
            prmtop_path=prmtop_path,
            rst7_path=rst7_path,
            run_dir=run_dir,
            platform=args.platform,
            cycles=cycles,
            md_steps=md_steps,
            attempts=attempts,
            CHK=CHK,
        )
    else:
        raise ValueError(f"Unsupported engine {engine!r}")
    wall_seconds = max(1.0e-3, float(time.time() - t_start))

    eq_info = detect_equilibration_capped(
        res["sphere_series"],
        min_discard=int(res["min_discard"]),
        min_keep=int(res["min_keep"]),
    )
    t0_idx = int(eq_info["equilibration_cycles_discarded"])
    mean_waters = float(eq_info["mean_value"])
    eq_density = CHK.density_from_waters_g_ml(mean_waters, radius_A=float(row["radius_A"]))
    mean_temp_K = float(np.mean(np.asarray(res["temp_series"][t0_idx:], dtype=float)))

    # Write cycle_trace.csv and LiveCoMS trace.csv / timing.json
    cycle_csv = run_dir / "cycle_trace.csv"
    trace_fields = [
        "cycle",
        "phase",
        "md_steps_completed",
        "sphere_waters",
        "total_active_waters",
        "accepted_moves_cum",
        "insertions_cum",
        "deletions_cum",
        "ghost_pool",
        "potential_kcal_mol",
        "temperature_K",
    ]
    with cycle_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=trace_fields, lineterminator="\n")
        w.writeheader()
        for idx, trow in enumerate(res["trace_rows"]):
            out_r = dict(trow)
            out_r["phase"] = "equil" if idx < t0_idx else "prod"
            w.writerow(out_r)

    livecoms_trace = run_dir / "trace.csv"
    with livecoms_trace.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["phase", "cycle", "n_waters_in_sphere"], lineterminator="\n")
        w.writeheader()
        for idx, trow in enumerate(res["trace_rows"]):
            w.writerow({
                "phase": "equil" if idx < t0_idx else "prod",
                "cycle": int(trow["cycle"]),
                "n_waters_in_sphere": int(trow["sphere_waters"]),
            })

    if condition in ("empty_eq", "overfilled_eq"):
        prod_acc = max(0, int(res["accepted_moves_total"]) - int(res["equil_accepted_moves"]))
        atomic_write_json(
            run_dir / "timing.json",
            {
                "n_protein_atoms": 0,
                "seed": int(row["seed"]),
                "adams_B": float(res["adams_B"]),
                "sphere_radius_A": float(row["radius_A"]),
                "temperature_K": CHK.TEMPERATURE_K,
                "excess_chemical_potential_kcal_per_mol": float(row["mu_ex_kcal_mol"]),
                "standard_volume_A3": CHK.STANDARD_VOLUME_A3,
                "gcmc_moves_attempted": int(cycles) * int(attempts),
                "gcmc_moves_accepted": int(res["accepted_moves_total"]),
                "gcmc_insertions_accepted": int(res["insertions_total"]),
                "gcmc_deletions_accepted": int(res["deletions_total"]),
                "gcmc_moves_accepted_equil": int(res["equil_accepted_moves"]),
                "gcmc_moves_accepted_production": int(prod_acc),
                "mean_waters_in_sphere": mean_waters,
                "mean_waters_first_half": float(eq_info["first_half_mean"]),
                "mean_waters_second_half": float(eq_info["second_half_mean"]),
                "wall_seconds": wall_seconds,
            },
        )

    packed_gpuh = (wall_seconds * float(args.gres_gpu)) / (3600.0 * float(args.k_packed))
    receipt_doc: dict[str, Any] = {
        "status": "completed",
        "stage": "bulk_tip3p_permeable_engine_ka_task",
        "task_id": int(row["task_id"]),
        "pack_id": int(row["pack_id"]),
        "task_uid": str(row["task_uid"]),
        "engine": engine,
        "condition": condition,
        "seed_id": str(row["seed_id"]),
        "seed": int(row["seed"]),
        "input_prmtop_sha256": prm_sha,
        "input_rst7_sha256": rst_sha,
        "mu_ex_kcal_mol": float(row["mu_ex_kcal_mol"]),
        "radius_A": float(row["radius_A"]),
        "standard_volume_A3": CHK.STANDARD_VOLUME_A3,
        "temperature_K": CHK.TEMPERATURE_K,
        "adams_B": float(res["adams_B"]),
        "num_ghost_waters": int(row["num_ghost_waters"]),
        "box_lengths_A": res["box_lengths_A"],
        "box_is_cuboidal": bool(res["box_is_cuboidal"]),
        "n0_hastings_symmetry_enabled": bool(res["n0_hastings_symmetry_enabled"]),
        "live_nonbonded_readback": res["live_nonbonded_readback"],
        "init_sphere_waters": int(res["init_sphere_waters"]),
        "completed_cycles": int(cycles),
        "md_steps_per_cycle": int(md_steps),
        "attempts_per_cycle": int(attempts),
        "equilibration_cycles_discarded": int(eq_info["equilibration_cycles_discarded"]),
        "production_cycles_kept": int(eq_info["production_cycles_kept"]),
        "statistical_inefficiency_g": float(eq_info["statistical_inefficiency_g"]),
        "n_effective_cycles": float(eq_info["n_effective"]),
        "split_half_drift_sd": float(eq_info["split_half_drift_sd"]),
        "accepted_moves_total": int(res["accepted_moves_total"]),
        "insertions_total": int(res["insertions_total"]),
        "deletions_total": int(res["deletions_total"]),
        "minimum_ghost_pool": int(res["minimum_ghost_pool"]),
        "mean_sphere_waters": mean_waters,
        "sd_sphere_waters": float(eq_info["sd_value"]),
        "equilibrium_density_g_mL": eq_density,
        "mean_temperature_K": mean_temp_K,
        "hostname": socket.gethostname(),
        "platform": str(args.platform),
        "python_executable": sys.executable,
        "k_packed": int(args.k_packed),
        "cpus_requested": int(args.cpus_requested),
        "omp_num_threads": int(os.environ.get("OMP_NUM_THREADS", "1")),
        "gres_gpu": int(args.gres_gpu),
        "wall_seconds": wall_seconds,
        "packed_gpu_hours": packed_gpuh,
        "run_dir": str(run_dir),
        "cycle_trace_sha256": CHK.sha256_file(cycle_csv),
        "final_state_xml_sha256": CHK.sha256_file(run_dir / "final_state.xml"),
    }
    atomic_write_json(args.out_receipt, receipt_doc)
    atomic_write_json(run_dir / "task_summary.json", receipt_doc)
    print(
        f"DONE task={row['task_id']} ({row['task_uid']}): init_N={res['init_sphere_waters']} "
        f"mean_N={mean_waters:.3f} rho={eq_density:.5f} g/mL acc={res['accepted_moves_total']} "
        f"wall={wall_seconds:.1f}s packed_gpuh={packed_gpuh:.4f}h",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
