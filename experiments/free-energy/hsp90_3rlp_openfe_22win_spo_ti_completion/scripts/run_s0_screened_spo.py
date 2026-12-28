#!/usr/bin/env python3
"""Run Phase 1a screened 6D SPO-GCMC S0 equilibration + 0.5 ns production with E/P/T/V/density telemetry."""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np

_KB_KJ_MOL_K = 0.00831446261815324
_KB_KCAL_MOL_K = 0.0019872042586408316
_KJ_MOL_NM3_TO_BAR = 16.6053906660
_DALTON_TO_G_ML_NM3 = 0.00166053906660


def adams_b_to_mu_ex_kcal(
    adams_b: float,
    radius_a: float,
    *,
    temperature_k: float = 300.0,
    standard_volume_a3: float = 30.345,
) -> float:
    """Convert target Adams B parameter on sphere radius_a to excess chemical potential (kcal/mol)."""
    v_sphere = (4.0 / 3.0) * math.pi * (float(radius_a) ** 3)
    kt = _KB_KCAL_MOL_K * float(temperature_k)
    return float(kt * (float(adams_b) - math.log(v_sphere / float(standard_volume_a3))))


def _stationarity_summary(values: list[float], detect_fn: Any) -> dict[str, Any]:
    arr = np.asarray([v for v in values if math.isfinite(v)], dtype=np.float64)
    if arr.size == 0:
        return {
            "n_samples": 0,
            "t0_cycle": 0,
            "statistical_inefficiency_g": 1.0,
            "n_eff": 0.0,
            "mean": None,
            "sd": None,
            "split_half_drift": None,
        }
    stats = detect_fn(arr.tolist())
    t0 = int(stats["t0_cycle"])
    tail = arr[t0:] if t0 < arr.size - 1 else arr
    half = max(1, tail.size // 2)
    drift = float(np.mean(tail[half:]) - np.mean(tail[:half])) if tail.size >= 2 else 0.0
    return {
        "n_samples": int(arr.size),
        "t0_cycle": t0,
        "statistical_inefficiency_g": float(stats["statistical_inefficiency_g"]),
        "n_eff": float(stats["n_effective"]),
        "mean": float(stats["post_t0_mean"]),
        "sd": float(stats["post_t0_sd"]),
        "split_half_drift": drift,
    }


def _wrap_context_molecules_primary_box(context: Any, omm_unit: Any) -> None:
    """Wrap every molecule COM strictly into the primary [0, 1)^3 triclinic box to prevent RST7 overflow."""
    st = context.getState(getPositions=True)
    pos_nm = np.asarray(st.getPositions(asNumpy=True).value_in_unit(omm_unit.nanometer), dtype=np.float64)
    box_nm = np.asarray(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(omm_unit.nanometer), dtype=np.float64)
    inv_box = np.linalg.inv(box_nm)
    for mol_atoms in context.getMolecules():
        idx = np.asarray(mol_atoms, dtype=np.int64)
        com = np.mean(pos_nm[idx], axis=0)
        frac = com @ inv_box
        shift = np.floor(frac) @ box_nm
        pos_nm[idx] -= shift[None, :]
    context.setPositions(pos_nm * omm_unit.nanometer)


def _compute_virial_pressure_bar(
    context: Any,
    mol_groups: list[tuple[np.ndarray, np.ndarray]],
    t_kin_k: float,
    vol_nm3: float,
    omm_unit: Any,
) -> float:
    pos0 = context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(omm_unit.nanometer)
    box0 = context.getState().getPeriodicBoxVectors(asNumpy=True).value_in_unit(omm_unit.nanometer)
    eps = 1.0e-4

    def _eval_scaled(vol_factor: float) -> float:
        scale = vol_factor ** (1.0 / 3.0)
        pos_s = pos0.copy()
        dscale = scale - 1.0
        for idx, w in mol_groups:
            com = (w[:, None] * pos0[idx]).sum(axis=0)
            pos_s[idx] += dscale * com[None, :]
        context.setPeriodicBoxVectors(*(box0 * scale))
        context.setPositions(pos_s)
        return float(context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(omm_unit.kilojoule_per_mole))

    try:
        u_plus = _eval_scaled(1.0 + eps)
        u_minus = _eval_scaled(1.0 - eps)
    finally:
        context.setPeriodicBoxVectors(*box0)
        context.setPositions(pos0)

    du_dv_kj_nm3 = (u_plus - u_minus) / (2.0 * eps * vol_nm3)
    p_ideal_kj_nm3 = float(len(mol_groups)) * _KB_KJ_MOL_K * t_kin_k / vol_nm3
    return (p_ideal_kj_nm3 - du_dv_kj_nm3) * _KJ_MOL_NM3_TO_BAR


def _run_wrapped_equilibration(
    *,
    solv_prmtop: Path,
    solv_inpcrd: Path,
    eq_dir: Path,
    prefix: str,
    eq_seed: int,
    csbrt_src: Path,
) -> tuple[Path, Path]:
    """Run UVT1 -> wrapped NPT (with CA restraints) -> UVT2 equilibration safely within RST7 bounds."""
    uvt2_top = eq_dir / f"{prefix}_uvt2.prmtop"
    uvt2_rst = eq_dir / f"{prefix}_uvt2.rst7"
    if uvt2_top.is_file() and uvt2_rst.is_file() and (eq_dir / "eq_wrapped.complete.json").is_file():
        return uvt2_top, uvt2_rst

    import openmm  # noqa: PLC0415
    from openmm import unit as omm_unit  # noqa: PLC0415
    import sire as sr  # noqa: PLC0415
    from csbrt.ev71_loch_common import (  # noqa: PLC0415
        BAROSTAT_FREQUENCY,
        CA_RESTRAINT_K,
        CsvStateWriter,
        MINIMIZATION_TOLERANCE_KJ_MOL_NM,
        NUM_GHOSTS,
        PRESSURE,
        ca_restraints,
        finalise_sampler_system,
        make_dynamics,
        make_sampler,
        randomise_velocities,
        run_with_csv_reports,
        save_physical_system,
        update_system_from_context,
        validate_gcmc_handoff,
        validate_physical_water_topology,
        validate_single_ligand,
    )

    sys0 = sr.load(str(solv_prmtop), str(solv_inpcrd))
    in_audit = validate_physical_water_topology(sys0, label="UVT1 input")
    validate_single_ligand(sys0, "LIG")
    in_waters = int(in_audit["water_molecules"])

    # Stage 1: UVT1
    sampler1 = make_sampler(
        sys0,
        attempts=500,
        batch_size=50,
        seed=eq_seed,
        log_file=eq_dir / f"{prefix}_uvt1.log",
        ghost_file=eq_dir / f"{prefix}_uvt1_ghosts.txt",
        platform="cuda",
    )
    dyn1 = make_dynamics(
        sampler1.system(),
        restraints=ca_restraints(sampler1.system()),
        restraint_k_kj_mol_nm2=CA_RESTRAINT_K,
        platform="cuda",
        precision="mixed",
    )
    sampler1.bind_dynamics(dyn1)
    ctx1 = dyn1.context()
    sampler1.delete_waters(ctx1)
    openmm.LocalEnergyMinimizer.minimize(ctx1, MINIMIZATION_TOLERANCE_KJ_MOL_NM * omm_unit.kilojoule_per_mole / omm_unit.nanometer, 0)
    randomise_velocities(ctx1, eq_seed)
    sampler1._num_attempts = 10000
    sampler1.move(ctx1)
    sampler1._num_attempts = 500
    csv1 = CsvStateWriter(eq_dir / f"{prefix}_data_uvt1.csv", ctx1)
    comp1 = 0
    try:
        for _ in range(50):
            sampler1.move(ctx1)
            sampler1.write_ghost_residues()
            comp1 = run_with_csv_reports(dyn1, ctx1, 5, comp1, 50, csv1)
    finally:
        csv1.close()
    _wrap_context_molecules_primary_box(ctx1, omm_unit)
    no_ghosts1 = finalise_sampler_system(sampler1, ctx1)
    ho1 = validate_gcmc_handoff(no_ghosts1, sampler1, input_water_count=in_waters, label="UVT1")
    save_physical_system(no_ghosts1, eq_dir / f"{prefix}_uvt1", expected_water_count=ho1["expected_physical_waters"])
    del ctx1, dyn1, sampler1

    # Stage 2: NPT (with CA restraints + periodic molecule wrap before save)
    uvt1_sys = sr.load(str(eq_dir / f"{prefix}_uvt1.prmtop"), str(eq_dir / f"{prefix}_uvt1.rst7"))
    uvt1_w = int(validate_physical_water_topology(uvt1_sys, label="NPT input")["water_molecules"])
    npt_dyn = make_dynamics(
        uvt1_sys,
        restraints=ca_restraints(uvt1_sys),
        restraint_k_kj_mol_nm2=CA_RESTRAINT_K,
        pressure=PRESSURE,
        barostat_frequency=BAROSTAT_FREQUENCY,
        platform="cuda",
        precision="mixed",
    )
    ctx2 = npt_dyn.context()
    randomise_velocities(ctx2, eq_seed + 1)
    csv2 = CsvStateWriter(eq_dir / f"{prefix}_data_npt.csv", ctx2)
    comp2 = 0
    try:
        while comp2 < 50000:
            comp2 = run_with_csv_reports(npt_dyn, ctx2, min(2500, 50000 - comp2), comp2, 2500, csv2)
    finally:
        csv2.close()
    _wrap_context_molecules_primary_box(ctx2, omm_unit)
    npt_sys = update_system_from_context(uvt1_sys, ctx2, enforce_periodic_box=False)
    save_physical_system(npt_sys, eq_dir / f"{prefix}_npt", expected_water_count=uvt1_w)
    del ctx2, npt_dyn

    # Stage 3: UVT2
    npt_loaded = sr.load(str(eq_dir / f"{prefix}_npt.prmtop"), str(eq_dir / f"{prefix}_npt.rst7"))
    npt_w = int(validate_physical_water_topology(npt_loaded, label="UVT2 input")["water_molecules"])
    sampler3 = make_sampler(
        npt_loaded,
        attempts=200,
        batch_size=50,
        seed=eq_seed + 2,
        log_file=eq_dir / f"{prefix}_uvt2.log",
        ghost_file=eq_dir / f"{prefix}_uvt2_ghosts.txt",
        platform="cuda",
    )
    dyn3 = make_dynamics(
        sampler3.system(),
        restraints=ca_restraints(sampler3.system()),
        restraint_k_kj_mol_nm2=CA_RESTRAINT_K,
        platform="cuda",
        precision="mixed",
    )
    sampler3.bind_dynamics(dyn3)
    ctx3 = dyn3.context()
    randomise_velocities(ctx3, eq_seed + 2)
    csv3 = CsvStateWriter(eq_dir / f"{prefix}_data_uvt2.csv", ctx3)
    comp3 = 0
    try:
        for _ in range(50):
            comp3 = run_with_csv_reports(dyn3, ctx3, 500, comp3, 500, csv3)
            sampler3.move(ctx3)
            sampler3.write_ghost_residues()
    finally:
        csv3.close()
    _wrap_context_molecules_primary_box(ctx3, omm_unit)
    no_ghosts3 = finalise_sampler_system(sampler3, ctx3)
    ho3 = validate_gcmc_handoff(no_ghosts3, sampler3, input_water_count=npt_w, label="UVT2")
    save_physical_system(no_ghosts3, eq_dir / f"{prefix}_uvt2", expected_water_count=ho3["expected_physical_waters"])
    del ctx3, dyn3, sampler3

    (eq_dir / "eq_wrapped.complete.json").write_text(json.dumps({"status": "completed"}) + "\n", encoding="utf-8")
    return uvt2_top, uvt2_rst


def run_one_s0(
    *,
    solv_prmtop: Path,
    solv_inpcrd: Path,
    out_dir: Path,
    prefix: str,
    rep: int,
    eq_seed: int,
    prod_seed: int,
    csbrt_src: Path,
    cycles: int = 1000,
    md_steps: int = 250,
    attempts: int = 400,
    batch_size: int = 50,
    gamma_wat: float = 1.0,
    cone_deg: float = 52.0,
    radius_a: float = 10.0,
    adams_b: float = -5.29,
    pressure_stride: int = 5,
) -> dict[str, Any]:
    out_dir = out_dir.resolve()
    eq_dir = out_dir / "eq"
    prod_dir = out_dir / "prod"
    eq_dir.mkdir(parents=True, exist_ok=True)
    prod_dir.mkdir(parents=True, exist_ok=True)

    summary_path = prod_dir / "s0_summary.json"
    final_top = prod_dir / f"{prefix}-final.prmtop"
    final_rst = prod_dir / f"{prefix}-final.rst7"
    if summary_path.is_file() and final_top.is_file() and final_rst.is_file():
        return json.loads(summary_path.read_text(encoding="utf-8"))

    sys.path.insert(0, str(csbrt_src.parent))
    sys.path.insert(0, str(csbrt_src))

    eq_top, eq_rst = _run_wrapped_equilibration(
        solv_prmtop=solv_prmtop,
        solv_inpcrd=solv_inpcrd,
        eq_dir=eq_dir,
        prefix=prefix,
        eq_seed=eq_seed,
        csbrt_src=csbrt_src,
    )

    from openmm import app, unit as omm_unit  # noqa: E402, PLC0415
    import sire as sr  # noqa: E402, PLC0415
    from csbrt.ev71_loch_common import (  # noqa: E402, PLC0415
        NUM_GHOSTS,
        ca_restraints,
        count_active_sphere_waters_in_context,
        detect_chodera_equilibration,
        finalise_sampler_system,
        make_dynamics,
        physical_water_audit,
        randomise_velocities,
        run_with_csv_reports,
        save_openmm_state_xml,
        save_physical_system,
        save_system,
        validate_gcmc_handoff,
        validate_physical_water_topology,
        validate_single_ligand,
    )
    from csbrt.spo_screened_voxel import make_screened_voxel_sampler  # noqa: E402, PLC0415

    t0 = time.monotonic()
    equilibrated = sr.load(str(eq_top), str(eq_rst))
    in_audit = validate_physical_water_topology(equilibrated, label="S0 screened input")
    validate_single_ligand(equilibrated, "LIG")
    in_waters = int(in_audit["water_molecules"])
    mu_ex_kcal = adams_b_to_mu_ex_kcal(adams_b, radius_a, temperature_k=300.0)

    ghost_file = prod_dir / f"{prefix}-gcmc-ghosts.txt"
    sampler = make_screened_voxel_sampler(
        equilibrated,
        bias_mode="spo_water_dominated",
        attempts=attempts,
        batch_size=batch_size,
        seed=prod_seed,
        log_file=prod_dir / f"{prefix}-gcmc.log",
        ghost_file=ghost_file,
        ligand_resname="LIG",
        platform="cuda",
        radius=f"{radius_a:g} A",
        excess_chemical_potential=f"{mu_ex_kcal:.6f} kcal/mol",
        num_ghost_waters=NUM_GHOSTS,
        gamma_wat=float(gamma_wat),
        cone_deg=float(cone_deg),
        enable_v_clash=True,
    )
    adams_b_readback = float(getattr(sampler, "_adams_b_val", adams_b))
    gcmc_sys = sampler.system()
    raw_audit = physical_water_audit(gcmc_sys)
    if int(raw_audit["water_molecules"]) != in_waters + NUM_GHOSTS:
        raise RuntimeError("Unexpected ghost buffer water count")
    top_paths = save_system(gcmc_sys, prod_dir / f"{prefix}-loch-ghosts")
    topology = app.AmberPrmtopFile(top_paths["prmtop"]).topology
    lig_indices = [a.index for r in topology.residues() if r.name == "LIG" for a in r.atoms()]

    dynamics = make_dynamics(
        gcmc_sys,
        restraints=ca_restraints(gcmc_sys),
        restraint_k_kj_mol_nm2=100.0,
        platform="cuda",
        precision="mixed",
    )
    sampler.bind_dynamics(dynamics)
    context = dynamics.context()
    randomise_velocities(context, prod_seed)

    omm_sys = context.getSystem()
    n_particles = omm_sys.getNumParticles()
    masses = np.array(
        [omm_sys.getParticleMass(i).value_in_unit(omm_unit.dalton) for i in range(n_particles)],
        dtype=np.float64,
    )
    total_mass_da = float(masses.sum())
    n_dof = max(1, 3 * n_particles - omm_sys.getNumConstraints() - 3)
    mol_groups: list[tuple[np.ndarray, np.ndarray]] = []
    for atom_tup in context.getMolecules():
        idx = np.asarray(atom_tup, dtype=np.int64)
        m_sub = masses[idx]
        m_sum = float(m_sub.sum())
        w = m_sub / m_sum if m_sum > 0.0 else np.full(len(idx), 1.0 / max(1, len(idx)), dtype=np.float64)
        mol_groups.append((idx, w))

    class _NoopCsv:
        def write(self, step: int, ctx: Any) -> None:
            pass

    csv_path = prod_dir / f"{prefix}_data_prod.csv"
    pot_series: list[float] = []
    temp_series: list[float] = []
    vol_series: list[float] = []
    dens_series: list[float] = []
    pres_series: list[float] = []
    water_series: list[float] = []

    completed = 0
    noop_csv = _NoopCsv()
    with csv_path.open("w", newline="", encoding="utf-8") as cfh:
        cw = csv.writer(cfh, lineterminator="\n")
        cw.writerow([
            "cycle",
            "step",
            "potential_kj_mol",
            "kinetic_kj_mol",
            "temperature_K",
            "volume_nm3",
            "density_g_ml",
            "pressure_bar",
            "post_md_waters",
            "post_gcmc_waters",
            "accepted_moves_cum",
            "insertions_cum",
            "deletions_cum",
        ])
        for cyc in range(cycles):
            completed = run_with_csv_reports(dynamics, context, md_steps, completed, md_steps, noop_csv)
            post_md_w, _ = count_active_sphere_waters_in_context(
                context, sampler, reference_indices=lig_indices, radius_angstrom=radius_a
            )
            sampler.move(context)
            post_w = int(sampler.num_waters())
            sampler.write_ghost_residues()

            st = context.getState(getEnergy=True)
            pot_kj = float(st.getPotentialEnergy().value_in_unit(omm_unit.kilojoule_per_mole))
            kin_kj = float(st.getKineticEnergy().value_in_unit(omm_unit.kilojoule_per_mole))
            vecs = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(omm_unit.nanometer)
            vol_nm3 = abs(float(np.dot(vecs[0], np.cross(vecs[1], vecs[2]))))
            temp_k = 2.0 * kin_kj / (float(n_dof) * _KB_KJ_MOL_K)
            dens_g_ml = total_mass_da * _DALTON_TO_G_ML_NM3 / vol_nm3

            p_bar_str = ""
            if cyc == 0 or ((cyc + 1) % pressure_stride == 0):
                p_bar = _compute_virial_pressure_bar(context, mol_groups, temp_k, vol_nm3, omm_unit)
                pres_series.append(p_bar)
                p_bar_str = f"{p_bar:.4f}"

            pot_series.append(pot_kj)
            temp_series.append(temp_k)
            vol_series.append(vol_nm3)
            dens_series.append(dens_g_ml)
            water_series.append(float(post_w))
            cw.writerow([
                cyc + 1,
                completed,
                f"{pot_kj:.4f}",
                f"{kin_kj:.4f}",
                f"{temp_k:.4f}",
                f"{vol_nm3:.6f}",
                f"{dens_g_ml:.6f}",
                p_bar_str,
                int(post_md_w),
                post_w,
                int(sampler.num_accepted_moves()),
                int(sampler.num_insertions()),
                int(sampler.num_deletions()),
            ])
            if (cyc + 1) % 25 == 0:
                cfh.flush()

    _wrap_context_molecules_primary_box(context, omm_unit)
    save_openmm_state_xml(context, prod_dir / f"{prefix}-final-state.xml")
    final_sys = finalise_sampler_system(sampler, context)
    handoff = validate_gcmc_handoff(final_sys, sampler, input_water_count=in_waters, label="S0 screened handoff")
    save_physical_system(
        final_sys,
        prod_dir / f"{prefix}-final",
        expected_water_count=handoff["expected_physical_waters"],
    )

    tot_attempts = int(cycles * attempts)
    tot_acc = int(sampler.num_accepted_moves())
    summary = {
        "status": "completed",
        "replicate": int(rep),
        "eq_seed": int(eq_seed),
        "prod_seed": int(prod_seed),
        "bias_mode": "spo_water_dominated",
        "gamma_wat": float(gamma_wat),
        "cone_deg": float(cone_deg),
        "enable_v_clash": True,
        "radius_angstrom": float(radius_a),
        "target_adams_b": float(adams_b),
        "adams_b_readback": adams_b_readback,
        "mu_ex_kcal_mol": float(mu_ex_kcal),
        "cycles": int(cycles),
        "md_steps_per_cycle": int(md_steps),
        "attempts_per_cycle": int(attempts),
        "total_attempts": tot_attempts,
        "accepted_moves": tot_acc,
        "insertions": int(sampler.num_insertions()),
        "deletions": int(sampler.num_deletions()),
        "acceptance_pct": round(100.0 * float(tot_acc) / max(1, tot_attempts), 6),
        "handoff": handoff,
        "water_occupancy": _stationarity_summary(water_series, detect_chodera_equilibration),
        "thermodynamics": {
            "potential_kj_mol": _stationarity_summary(pot_series, detect_chodera_equilibration),
            "temperature_K": _stationarity_summary(temp_series, detect_chodera_equilibration),
            "volume_nm3": _stationarity_summary(vol_series, detect_chodera_equilibration),
            "density_g_ml": _stationarity_summary(dens_series, detect_chodera_equilibration),
            "pressure_bar": _stationarity_summary(pres_series, detect_chodera_equilibration),
        },
        "wall_seconds": round(time.monotonic() - t0, 3),
    }
    tmp = summary_path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    tmp.replace(summary_path)
    return summary


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--rep", type=int, required=True)
    ap.add_argument("--solv-prmtop", type=Path, required=True)
    ap.add_argument("--solv-inpcrd", type=Path, required=True)
    ap.add_argument("--work-root", type=Path, required=True)
    ap.add_argument("--csbrt-src", type=Path, required=True)
    ap.add_argument("--cycles", type=int, default=1000)
    ap.add_argument("--md-steps", type=int, default=250)
    ap.add_argument("--attempts", type=int, default=400)
    args = ap.parse_args(argv)

    with args.manifest.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    match = [r for r in rows if int(r["replicate"]) == args.rep]
    if not match:
        raise ValueError(f"Replicate {args.rep} not found in {args.manifest}")
    row = match[0]
    out_dir = args.work_root / "s0_screened_spo" / "cmpd_16" / f"rep{args.rep}"
    summ = run_one_s0(
        solv_prmtop=args.solv_prmtop,
        solv_inpcrd=args.solv_inpcrd,
        out_dir=out_dir,
        prefix="hsp90_cmpd_16",
        rep=args.rep,
        eq_seed=int(row["eq_seed"]),
        prod_seed=int(row["prod_seed"]),
        csbrt_src=args.csbrt_src,
        cycles=args.cycles,
        md_steps=args.md_steps,
        attempts=args.attempts,
    )
    print(json.dumps({"rep": args.rep, "accepted_moves": summ["accepted_moves"], "acceptance_pct": summ["acceptance_pct"]}), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
