#!/usr/bin/env python3
"""Run EV-A71 2A HS001 hyperparameter grid or bidirectional B(t) switching for one seed."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys
import time

import numpy as np
import sire as sr
import sire.system  # noqa: F401

sys.path.insert(0, str(Path(__file__).resolve().parent / "csbrt"))
from ev71_loch_common import (  # noqa: E402
    DEFAULT_BATCH_SIZE,
    TEMPERATURE_K,
    ca_restraints,
    make_dynamics,
    make_sampler,
    physical_water_audit,
    randomise_velocities,
    validate_single_ligand,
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
    validate_sphere_environment,
    validate_sphere_fits_box,
)
from gci_rex import set_sampler_target_b  # noqa: E402
from pipeline_utils import complete_checkpoint, query_num_waters, sha256, write_json_atomic  # noqa: E402


LADDER_36 = [
    -30.0, -28.5, -27.0, -25.5, -24.0, -22.5, -22.0, -21.5, -21.0, -20.5, -20.0, -19.5,
    -19.0, -18.5, -18.0, -17.75, -17.5, -17.25, -17.125, -17.0, -16.75, -16.5,
    -16.25, -16.0, -15.5, -15.0, -14.5, -14.0, -13.5, -13.0, -11.5, -10.0, -8.5, -7.0,
    -5.5, -4.0,
]
TRANSITION_B = [-20.5, -19.5, -18.5, -17.75, -17.25, -16.75, -16.0, -15.0]
HS001_CENTRE_A = (13.7307, 35.1863, 42.4111)
RADIUS_A = 4.0
NUM_GHOSTS = 100
MU_HYDRATION = -6.09


def _setup_system_and_sampler(
    *,
    prmtop: Path,
    rst7: Path,
    out_dir: Path,
    prefix: str,
    init_b: float,
    attempts: int,
    seed: int,
    gcmc_platform: str,
    md_platform: str,
    precision: str,
):
    loaded = sr.load(str(prmtop), str(rst7))
    validate_single_ligand(loaded, "LIG")
    n_in_waters = int(physical_water_audit(loaded)["water_molecules"])
    system, dummy_index, reference = add_dummy_atom(loaded, HS001_CENTRE_A)
    validate_dummy_atom(system, centre=HS001_CENTRE_A)
    validate_sphere_fits_box(system, RADIUS_A)
    validate_sphere_environment(system, reference, RADIUS_A, min_solute_clearance_angstrom=2.0)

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
        seed=seed,
        log_file=out_dir / f"{prefix}-gcmc.log",
        ghost_file=out_dir / f"{prefix}-ghosts.txt",
        ligand_resname="LIG",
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
    restraints = list(ca_restraints(gcmc_system)) + [dummy_index]
    dynamics = make_dynamics(
        gcmc_system,
        restraints=restraints,
        platform=md_platform,
        precision=precision,
    )
    sampler.bind_dynamics(dynamics)
    context = dynamics.context()
    validate_dummy_particle(context, dummy_index)
    return sampler, dynamics, context, n_in_waters, reference


def _run_ramp(
    *,
    prmtop: Path,
    rst7: Path,
    out_dir: Path,
    seed_index: int,
    cycles_per_rung: int,
    attempts: int,
    md_steps: int,
    gcmc_platform: str,
    md_platform: str,
    precision: str,
) -> dict[str, object]:
    started = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    base_seed = 20261205 + 10000 + 1000 * seed_index + (500 if cycles_per_rung > 10 else 0)
    prefix = f"neq_c{cycles_per_rung}"

    sampler, dynamics, context, _, _ = _setup_system_and_sampler(
        prmtop=prmtop,
        rst7=rst7,
        out_dir=out_dir,
        prefix=prefix,
        init_b=LADDER_36[0],
        attempts=attempts,
        seed=base_seed,
        gcmc_platform=gcmc_platform,
        md_platform=md_platform,
        precision=precision,
    )
    init_positions = context.getState(getPositions=True).getPositions()
    init_water_state = np.asarray(sampler.water_state(), dtype=np.int32).copy()

    def _execute_direction(direction: str, b_seq: list[float], dir_seed: int, csv_path: Path) -> None:
        context.setPositions(init_positions)
        sampler._set_water_state(context, states=init_water_state, force=True)
        if direction == "fwd":
            sampler.delete_waters(context)
        sampler.reset()
        sampler.bind_dynamics(dynamics)
        randomise_velocities(context, dir_seed)

        if direction == "rev":
            # Equilibrate hydrated state at B = -4 before ramping downward.
            set_sampler_target_b(sampler, b_seq[0])
            for _ in range(25):
                dynamics.run(md_steps, save_frequency=0, auto_fix_minimise=False)
                sampler.move(context)

        with csv_path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow([
                "rung_index", "window", "target_b", "cycle_in_rung",
                "sphere_waters", "ghost_pool", "accepted_moves",
            ])
            for r_pos, b_val in enumerate(b_seq):
                win_idx = r_pos if direction == "fwd" else (len(b_seq) - 1 - r_pos)
                set_sampler_target_b(sampler, b_val)
                for cyc in range(cycles_per_rung):
                    dynamics.run(md_steps, save_frequency=0, auto_fix_minimise=False)
                    sampler.move(context)
                    n_wat = int(query_num_waters(sampler, context))
                    pool = int(ghost_pool_size(sampler))
                    if pool < 1:
                        raise RuntimeError(f"Ghost reservoir exhausted at {direction} B={b_val}")
                    w.writerow([
                        r_pos,
                        f"{win_idx:02d}",
                        f"{b_val:.6g}",
                        cyc + 1,
                        n_wat,
                        pool,
                        int(sampler.num_accepted_moves()),
                    ])
            fh.flush()

    fwd_csv = out_dir / "fwd_ramp.csv"
    rev_csv = out_dir / "rev_ramp.csv"
    _execute_direction("fwd", LADDER_36, base_seed + 1, fwd_csv)
    _execute_direction("rev", list(reversed(LADDER_36)), base_seed + 2, rev_csv)

    elapsed = time.time() - started
    payload = {
        "status": "completed",
        "mode": prefix,
        "seed_index": seed_index,
        "cycles_per_rung": cycles_per_rung,
        "attempts": attempts,
        "md_steps": md_steps,
        "elapsed_seconds": elapsed,
    }
    write_json_atomic(out_dir / "done.json", payload)
    print(f"[{prefix}] seed={seed_index} completed in {elapsed:.1f} s", flush=True)
    return payload


def _run_transition_grid(
    *,
    prmtop: Path,
    rst7: Path,
    out_dir: Path,
    tag: str,
    seed_index: int,
    cycles: int,
    attempts: int,
    md_steps: int,
    gcmc_platform: str,
    md_platform: str,
    precision: str,
) -> dict[str, object]:
    started = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    base_seed = 20261205 + 30000 + 1000 * seed_index + md_steps + attempts
    prefix = f"hs001_{tag}"

    sampler, dynamics, context, n_in_waters, reference = _setup_system_and_sampler(
        prmtop=prmtop,
        rst7=rst7,
        out_dir=out_dir,
        prefix=prefix,
        init_b=TRANSITION_B[0],
        attempts=attempts,
        seed=base_seed,
        gcmc_platform=gcmc_platform,
        md_platform=md_platform,
        precision=precision,
    )
    init_positions = context.getState(getPositions=True).getPositions()
    init_water_state = np.asarray(sampler.water_state(), dtype=np.int32).copy()

    kt = kt_kcal_per_mol(TEMPERATURE_K)
    b_equil = equilibrium_b(
        radius_angstrom=RADIUS_A,
        mu_hydration_kcal_per_mol=MU_HYDRATION,
        standard_volume_angstrom3=GCI_STANDARD_VOLUME_ANGSTROM3,
        temperature_K=TEMPERATURE_K,
    )
    prm_sha = sha256(prmtop)
    rst_sha = sha256(rst7)

    for w_idx, target_b in enumerate(TRANSITION_B):
        w_dir = out_dir / f"window_{w_idx:02d}"
        w_dir.mkdir(parents=True, exist_ok=True)
        w_seed = base_seed + w_idx

        context.setPositions(init_positions)
        sampler._set_water_state(context, states=init_water_state, force=True)
        sampler.reset()
        sampler.bind_dynamics(dynamics)
        randomise_velocities(context, w_seed)
        adams_val = set_sampler_target_b(sampler, target_b)

        tcsv = w_dir / f"{prefix}_titration.csv"
        tjson = w_dir / f"{prefix}_titration.json"
        writer = TitrationWriter(tcsv)
        min_pool = NUM_GHOSTS
        completed_steps = 0
        occ = []
        try:
            for cyc in range(cycles):
                dynamics.run(md_steps, save_frequency=0, auto_fix_minimise=False)
                completed_steps += md_steps
                sampler.move(context)
                n_wat = int(query_num_waters(sampler, context))
                pool = int(ghost_pool_size(sampler))
                min_pool = min(min_pool, pool)
                if pool < 1:
                    raise RuntimeError(f"{tag} w={w_idx} B={target_b}: ghost reservoir exhausted")
                occ.append(n_wat)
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
        write_json_atomic(
            tjson,
            {
                "stage": "gci_window",
                "tag": tag,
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
                "sphere_centre_angstrom": list(HS001_CENTRE_A),
                "reference": reference,
                "num_ghost_waters": NUM_GHOSTS,
                "minimum_ghost_pool": int(min_pool),
                "input_physical_waters": n_in_waters,
                "cycles": int(cycles),
                "attempts_per_cycle": int(attempts),
                "md_steps_per_cycle": int(md_steps),
                "seed": int(w_seed),
                "input_prmtop_sha256": prm_sha,
                "input_rst7_sha256": rst_sha,
                "titration_csv": tcsv.name,
            },
        )
        complete_checkpoint(
            w_dir / "gci_window.complete.json",
            signature={"stage": "gci_window", "tag": tag, "window_index": w_idx, "seed": w_seed},
            outputs=[tcsv, tjson],
            details={"mean_n_last_half": float(np.mean(occ[len(occ) // 2 :]))},
        )

    elapsed = time.time() - started
    payload = {
        "status": "completed",
        "mode": tag,
        "seed_index": seed_index,
        "cycles": cycles,
        "attempts": attempts,
        "md_steps": md_steps,
        "elapsed_seconds": elapsed,
    }
    write_json_atomic(out_dir / "done.json", payload)
    print(f"[{tag}] seed={seed_index} completed in {elapsed:.1f} s", flush=True)
    return payload


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--mode",
        required=True,
        choices=("neq_fast", "neq_slow", "grid_05", "grid_80_400", "grid_80_2000"),
    )
    ap.add_argument("--seed-index", type=int, required=True)
    ap.add_argument("--prmtop", type=Path, required=True)
    ap.add_argument("--rst7", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--gcmc-platform", default="cuda", choices=("cuda", "opencl"))
    ap.add_argument("--md-platform", default="cuda", choices=("cuda", "opencl", "cpu"))
    ap.add_argument("--precision", default="mixed")
    args = ap.parse_args()

    seed_id = f"seed_{args.seed_index:02d}"
    seed_root = args.output_dir / seed_id
    seed_root.mkdir(parents=True, exist_ok=True)
    prm = args.prmtop.resolve()
    rst = args.rst7.resolve()

    if args.mode == "neq_fast":
        _run_ramp(
            prmtop=prm, rst7=rst, out_dir=seed_root / "neq_fast",
            seed_index=args.seed_index, cycles_per_rung=5, attempts=400, md_steps=250,
            gcmc_platform=args.gcmc_platform, md_platform=args.md_platform, precision=args.precision,
        )
    elif args.mode == "neq_slow":
        _run_ramp(
            prmtop=prm, rst7=rst, out_dir=seed_root / "neq_slow",
            seed_index=args.seed_index, cycles_per_rung=25, attempts=400, md_steps=250,
            gcmc_platform=args.gcmc_platform, md_platform=args.md_platform, precision=args.precision,
        )
    elif args.mode == "grid_05":
        r1 = _run_transition_grid(
            prmtop=prm, rst7=rst, out_dir=seed_root / "grid_c05_400",
            tag="c05_400", seed_index=args.seed_index, cycles=50, attempts=400, md_steps=250,
            gcmc_platform=args.gcmc_platform, md_platform=args.md_platform, precision=args.precision,
        )
        r2 = _run_transition_grid(
            prmtop=prm, rst7=rst, out_dir=seed_root / "grid_c05_2000",
            tag="c05_2000", seed_index=args.seed_index, cycles=50, attempts=2000, md_steps=250,
            gcmc_platform=args.gcmc_platform, md_platform=args.md_platform, precision=args.precision,
        )
        write_json_atomic(seed_root / "grid_05_done.json", {"status": "completed", "c05_400": r1, "c05_2000": r2})
    elif args.mode == "grid_80_400":
        _run_transition_grid(
            prmtop=prm, rst7=rst, out_dir=seed_root / "grid_c80_400",
            tag="c80_400", seed_index=args.seed_index, cycles=50, attempts=400, md_steps=4000,
            gcmc_platform=args.gcmc_platform, md_platform=args.md_platform, precision=args.precision,
        )
    elif args.mode == "grid_80_2000":
        _run_transition_grid(
            prmtop=prm, rst7=rst, out_dir=seed_root / "grid_c80_2000",
            tag="c80_2000", seed_index=args.seed_index, cycles=50, attempts=2000, md_steps=4000,
            gcmc_platform=args.gcmc_platform, md_platform=args.md_platform, precision=args.precision,
        )


if __name__ == "__main__":
    main()
