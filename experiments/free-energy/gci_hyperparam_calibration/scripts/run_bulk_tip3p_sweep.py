#!/usr/bin/env python3
"""Run one seeded 36-window GCI sweep on bulk TIP3P (KA1 restrained vs KA2 permeable)."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
import openmm
from openmm import unit
import sire as sr
import sire.system  # noqa: F401

sys.path.insert(0, str(Path(__file__).resolve().parent / "csbrt"))
from ev71_loch_common import (  # noqa: E402
    DEFAULT_BATCH_SIZE,
    TEMPERATURE_K,
    TIMESTEP_FS,
    make_dynamics,
    make_sampler,
    physical_water_audit,
    randomise_velocities,
)
from gci_common import (  # noqa: E402
    GCI_STANDARD_VOLUME_ANGSTROM3,
    TitrationWriter,
    add_dummy_atom,
    assert_loch_adams_matches,
    equilibrium_b,
    ghost_pool_size,
    kt_kcal_per_mol,
    mu_from_target_b,
    sphere_volume_angstrom3,
    validate_dummy_atom,
    validate_dummy_particle,
    validate_sphere_fits_box,
)
from gci_rex import set_sampler_target_b  # noqa: E402
from pipeline_utils import complete_checkpoint, query_num_waters, sha256, write_json_atomic  # noqa: E402


LADDER = [
    -30.0, -28.5, -27.0, -25.5, -24.0, -22.5, -22.0, -21.5, -21.0, -20.5, -20.0, -19.5,
    -19.0, -18.5, -18.0, -17.75, -17.5, -17.25, -17.125, -17.0, -16.75, -16.5,
    -16.25, -16.0, -15.5, -15.0, -14.5, -14.0, -13.5, -13.0, -11.5, -10.0, -8.5, -7.0,
    -5.5, -4.0,
]
CENTRE_A = (15.0, 15.0, 15.0)
RADIUS_A = 4.0
NUM_GHOSTS = 100
MU_HYDRATION = -6.09
R_WALL_NM = 0.408
R_IN_NM = 0.398
K_WALL_KJ = 80000.0
K_IN_KJ = 80000.0


def _add_cavity_walls(
    context: openmm.Context,
    bulk_oxygens: list[int],
    pool_oxygens: list[int],
    centre_a: tuple[float, float, float],
) -> None:
    """Install outer bulk exclusion and inner GCMC-pool confinement forces."""
    system = context.getSystem()
    cx, cy, cz = [0.1 * float(v) for v in centre_a]

    outer = openmm.CustomExternalForce(
        "0.5 * k_wall * step(r_wall - d) * (r_wall - d)^2; "
        "d = periodicdistance(x, y, z, x0, y0, z0)"
    )
    outer.addGlobalParameter("k_wall", K_WALL_KJ)
    outer.addGlobalParameter("r_wall", R_WALL_NM)
    outer.addGlobalParameter("x0", cx)
    outer.addGlobalParameter("y0", cy)
    outer.addGlobalParameter("z0", cz)
    for idx in bulk_oxygens:
        outer.addParticle(int(idx), [])
    system.addForce(outer)

    inner = openmm.CustomExternalForce(
        "0.5 * k_in * step(d - r_in) * (d - r_in)^2; "
        "d = periodicdistance(x, y, z, x0, y0, z0)"
    )
    # Toggled to 0.0 during sampler.move(context) so Gelb PME energy has zero wall bias.
    inner.addGlobalParameter("k_in", K_IN_KJ)
    inner.addGlobalParameter("r_in", R_IN_NM)
    inner.addGlobalParameter("x0", cx)
    inner.addGlobalParameter("y0", cy)
    inner.addGlobalParameter("z0", cz)
    for idx in pool_oxygens:
        inner.addParticle(int(idx), [])
    system.addForce(inner)

    context.reinitialize(preserveState=True)


def _run_arm(
    *,
    arm_name: str,
    prmtop: Path,
    rst7: Path,
    out_dir: Path,
    prefix: str,
    base_seed: int,
    cycles: int,
    attempts: int,
    md_steps: int,
    restrained: bool,
    gcmc_platform: str,
    md_platform: str,
    precision: str,
) -> dict[str, object]:
    started = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    input_top = prmtop.resolve()
    input_rst = rst7.resolve()

    loaded = sr.load(str(input_top), str(input_rst))
    audit_in = physical_water_audit(loaded)
    n_bulk_waters = int(audit_in["water_molecules"])

    system, dummy_index, reference = add_dummy_atom(loaded, CENTRE_A)
    validate_dummy_atom(system, centre=CENTRE_A)
    validate_sphere_fits_box(system, RADIUS_A)

    init_b = LADDER[0]
    init_mu = mu_from_target_b(
        init_b,
        radius_angstrom=RADIUS_A,
        standard_volume_angstrom3=GCI_STANDARD_VOLUME_ANGSTROM3,
        temperature_K=TEMPERATURE_K,
    )
    sampler = make_sampler(
        system,
        attempts=attempts,
        batch_size=DEFAULT_BATCH_SIZE,
        seed=base_seed,
        log_file=out_dir / f"{prefix}-gcmc.log",
        ghost_file=out_dir / f"{prefix}-ghosts.txt",
        platform=gcmc_platform,
        reference=reference,
        radius=f"{RADIUS_A:.12g} A",
        excess_chemical_potential=f"{init_mu:.12g} kcal/mol",
        standard_volume=f"{GCI_STANDARD_VOLUME_ANGSTROM3:.12g} A^3",
        num_ghost_waters=NUM_GHOSTS,
        adams_shift=0.0,
        bulk_sampling_probability=0.0,
    )
    assert_loch_adams_matches(sampler, init_b)

    gcmc_system = sampler.system()
    dynamics = make_dynamics(
        gcmc_system,
        restraints=[dummy_index],
        platform=md_platform,
        precision=precision,
    )
    context = dynamics.context()
    validate_dummy_particle(context, dummy_index)

    water_oxygens = [int(i) for i in getattr(sampler, "_water_indices")]
    if len(water_oxygens) != n_bulk_waters + NUM_GHOSTS:
        raise RuntimeError(
            f"Expected {n_bulk_waters + NUM_GHOSTS} water oxygens, got {len(water_oxygens)}"
        )
    bulk_oxygens = water_oxygens[:n_bulk_waters]
    pool_oxygens = water_oxygens[n_bulk_waters:]

    if restrained:
        # Place all 100 inactive ghost pool waters inside r < 2.5 A around CENTRE_A
        # before enabling the inner cavity wall so no ghost experiences an impulse.
        pos_nm = context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        cx_nm, cy_nm, cz_nm = [0.1 * float(v) for v in CENTRE_A]
        rng_g = np.random.default_rng(base_seed + 999)
        for o_idx in pool_oxygens:
            u = rng_g.random(3)
            r = 0.25 * (u[0] ** (1.0 / 3.0))
            cos_t = 2.0 * u[1] - 1.0
            sin_t = math.sqrt(max(0.0, 1.0 - cos_t * cos_t))
            phi = 2.0 * math.pi * u[2]
            new_o = np.array([
                cx_nm + r * sin_t * math.cos(phi),
                cy_nm + r * sin_t * math.sin(phi),
                cz_nm + r * cos_t,
            ])
            shift = new_o - pos_nm[o_idx]
            for j in range(3):
                pos_nm[o_idx + j] += shift
        context.setPositions(pos_nm * unit.nanometer)
        _add_cavity_walls(context, bulk_oxygens, pool_oxygens, CENTRE_A)

    sampler.bind_dynamics(dynamics)
    init_positions = context.getState(getPositions=True).getPositions()
    init_water_state = np.asarray(sampler.water_state(), dtype=np.int32).copy()

    kt = kt_kcal_per_mol(TEMPERATURE_K)
    b_equil = equilibrium_b(
        radius_angstrom=RADIUS_A,
        mu_hydration_kcal_per_mol=MU_HYDRATION,
        standard_volume_angstrom3=GCI_STANDARD_VOLUME_ANGSTROM3,
        temperature_K=TEMPERATURE_K,
    )
    prm_sha = sha256(input_top)
    rst_sha = sha256(input_rst)

    win_summaries = []
    for w_idx, target_b in enumerate(LADDER):
        w_dir = out_dir / f"window_{w_idx:02d}"
        w_dir.mkdir(parents=True, exist_ok=True)
        w_seed = base_seed + w_idx

        context.setPositions(init_positions)
        sampler._set_water_state(context, states=init_water_state, force=True)
        sampler.delete_waters(context)
        sampler.reset()
        sampler.bind_dynamics(dynamics)
        randomise_velocities(context, w_seed)
        adams_val = set_sampler_target_b(sampler, target_b)

        tcsv = w_dir / f"{prefix}_titration.csv"
        tjson = w_dir / f"{prefix}_titration.json"
        writer = TitrationWriter(tcsv)

        min_pool = NUM_GHOSTS
        completed_steps = 0
        occ_series = []
        occ_post_md_series = []
        try:
            for cyc in range(cycles):
                if restrained:
                    context.setParameter("k_in", K_IN_KJ)
                dynamics.run(md_steps, save_frequency=0, auto_fix_minimise=False)
                completed_steps += md_steps
                if restrained:
                    context.setParameter("k_in", 0.0)
                n_post_md = int(query_num_waters(sampler, context))
                sampler.move(context)
                n_wat = int(query_num_waters(sampler, context))
                pool = int(ghost_pool_size(sampler))
                min_pool = min(min_pool, pool)
                if pool < 1:
                    raise RuntimeError(
                        f"{arm_name} window {w_idx:02d} B={target_b}: ghost reservoir exhausted"
                    )
                occ_series.append(n_wat)
                occ_post_md_series.append(n_post_md)
                writer.write(
                    step=(cyc + 1) * attempts,
                    cycle=cyc + 1,
                    md_steps_completed=completed_steps,
                    sphere_waters=n_wat,
                    accepted_moves=int(sampler.num_accepted_moves()),
                    accepted_attempts=int(sampler.num_accepted_attempts()),
                    insertions=int(sampler.num_insertions()),
                    deletions=int(sampler.num_deletions()),
                    ghost_pool=pool,
                )
        finally:
            writer.close()

        mu_val = mu_from_target_b(
            target_b,
            radius_angstrom=RADIUS_A,
            standard_volume_angstrom3=GCI_STANDARD_VOLUME_ANGSTROM3,
            temperature_K=TEMPERATURE_K,
        )
        meta = {
            "stage": "gci_window",
            "arm": arm_name,
            "restrained_walls": restrained,
            "window_index": w_idx,
            "prefix": prefix,
            "target_b": float(target_b),
            "adams_value_from_loch": float(adams_val),
            "mu_kcal_per_mol": float(mu_val),
            "adams_shift": 0.0,
            "radius_angstrom": RADIUS_A,
            "sphere_volume_angstrom3": sphere_volume_angstrom3(RADIUS_A),
            "standard_volume_angstrom3": GCI_STANDARD_VOLUME_ANGSTROM3,
            "bulk_sampling_probability": 0.0,
            "temperature_K": TEMPERATURE_K,
            "kt_kcal_per_mol": kt,
            "mu_hydration_kcal_per_mol": MU_HYDRATION,
            "equilibrium_b": b_equil,
            "sphere_centre_angstrom": list(CENTRE_A),
            "reference": reference,
            "num_ghost_waters": NUM_GHOSTS,
            "minimum_ghost_pool": int(min_pool),
            "input_physical_waters": n_bulk_waters,
            "cycles": int(cycles),
            "attempts_per_cycle": int(attempts),
            "md_steps_per_cycle": int(md_steps),
            "seed": int(w_seed),
            "input_prmtop_sha256": prm_sha,
            "input_rst7_sha256": rst_sha,
            "titration_csv": tcsv.name,
            "mean_n_post_md_last_half": float(np.mean(occ_post_md_series[len(occ_post_md_series) // 2 :])),
        }
        write_json_atomic(tjson, meta)
        complete_checkpoint(
            w_dir / "gci_window.complete.json",
            signature={"stage": "gci_window", "arm": arm_name, "window_index": w_idx, "seed": w_seed},
            outputs=[tcsv, tjson],
            details={
                "mean_n_last_half": float(np.mean(occ_series[len(occ_series) // 2 :])),
                "mean_n_post_md_last_half": float(np.mean(occ_post_md_series[len(occ_post_md_series) // 2 :])),
            },
        )
        win_summaries.append((
            w_idx,
            target_b,
            float(np.mean(occ_series[len(occ_series) // 2 :])),
            float(np.mean(occ_post_md_series[len(occ_post_md_series) // 2 :])),
        ))
        print(
            f"[{arm_name}] w={w_idx:02d} B={target_b:+6.2f} <N>_gcmc={win_summaries[-1][2]:.3f} "
            f"<N>_md={win_summaries[-1][3]:.3f} min_pool={min_pool}",
            flush=True,
        )

    elapsed = time.time() - started
    print(f"[{arm_name}] completed {len(LADDER)} windows in {elapsed:.1f} s", flush=True)
    return {"arm": arm_name, "elapsed_seconds": elapsed, "windows": len(LADDER)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed-index", type=int, required=True)
    ap.add_argument("--restrained-prmtop", type=Path, required=True)
    ap.add_argument("--restrained-rst7", type=Path, required=True)
    ap.add_argument("--permeable-prmtop", type=Path, required=True)
    ap.add_argument("--permeable-rst7", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--cycles", type=int, default=100)
    ap.add_argument("--attempts", type=int, default=1000)
    ap.add_argument("--md-steps", type=int, default=1000)
    ap.add_argument("--permeable-cycles", type=int, default=80)
    ap.add_argument("--permeable-attempts", type=int, default=400)
    ap.add_argument("--permeable-md-steps", type=int, default=4000)
    ap.add_argument("--gcmc-platform", default="cuda", choices=("cuda", "opencl"))
    ap.add_argument("--md-platform", default="cuda", choices=("cuda", "opencl", "cpu"))
    ap.add_argument("--precision", default="mixed")
    args = ap.parse_args()

    seed_id = f"seed_{args.seed_index:02d}"
    base_seed = 20261205 + 1000 * args.seed_index
    seed_dir = args.output_dir / seed_id
    seed_dir.mkdir(parents=True, exist_ok=True)

    res_last = seed_dir / "restrained" / "window_35" / "gci_window.complete.json"
    if res_last.is_file():
        res_info = {"arm": f"{seed_id}_restrained", "reused": True, "windows": 36}
    else:
        res_info = _run_arm(
            arm_name=f"{seed_id}_restrained",
            prmtop=args.restrained_prmtop,
            rst7=args.restrained_rst7,
            out_dir=seed_dir / "restrained",
            prefix="bulk_res",
            base_seed=base_seed,
            cycles=args.cycles,
            attempts=args.attempts,
            md_steps=args.md_steps,
            restrained=True,
            gcmc_platform=args.gcmc_platform,
            md_platform=args.md_platform,
            precision=args.precision,
        )
    perm_info = _run_arm(
        arm_name=f"{seed_id}_permeable",
        prmtop=args.permeable_prmtop,
        rst7=args.permeable_rst7,
        out_dir=seed_dir / "permeable",
        prefix="bulk_perm",
        base_seed=base_seed + 500,
        cycles=args.permeable_cycles,
        attempts=args.permeable_attempts,
        md_steps=args.permeable_md_steps,
        restrained=False,
        gcmc_platform=args.gcmc_platform,
        md_platform=args.md_platform,
        precision=args.precision,
    )
    write_json_atomic(
        seed_dir / "bulk_seed_done.json",
        {
            "status": "completed",
            "seed_id": seed_id,
            "seed_index": args.seed_index,
            "restrained": res_info,
            "permeable": perm_info,
        },
    )


if __name__ == "__main__":
    main()
