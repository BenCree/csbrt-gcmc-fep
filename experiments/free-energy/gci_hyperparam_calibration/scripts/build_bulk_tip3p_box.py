#!/usr/bin/env python3
"""Build equilibrated 30 A cubic bulk TIP3P water boxes for KA1 (restrained cavity) and KA2 (permeable).

Creates two AMBER prmtop/rst7 pairs in ``--output-dir``:
- ``bulk_tip3p_restrained.{prmtop,rst7}``: bulk TIP3P waters outside r >= 4.05 A
  around box centre (15.0, 15.0, 15.0) A, equilibrated 20 ps NVT at 300 K with
  the flat-bottom outer exclusion wall so bulk solvent smoothly solvates the
  4.0 A GCMC cavity without diffusing inside.
- ``bulk_tip3p_permeable.{prmtop,rst7}``: uniform bulk TIP3P water box at
  30.0 x 30.0 x 30.0 A equilibrated 20 ps NVT at 300 K without boundary wall.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

import numpy as np
import openmm
from openmm import app, unit
import parmed
import sire as sr

sys.path.insert(0, str(Path(__file__).resolve().parent / "csbrt"))
from ev71_loch_common import TEMPERATURE_K, TIMESTEP_FS  # noqa: E402
from gci_common import add_dummy_atom, validate_sphere_fits_box  # noqa: E402


BOX_NM = 3.0
CENTRE_NM = (1.5, 1.5, 1.5)
CENTRE_A = (15.0, 15.0, 15.0)
R_WALL_NM = 0.408
K_WALL_KJ_MOL_NM2 = 80000.0


def _build_base_box(seed: int) -> tuple[app.Topology, openmm.System, unit.Quantity]:
    ff = app.ForceField("amber14/tip3p.xml")
    modeller = app.Modeller(app.Topology(), [])
    modeller.addSolvent(
        ff,
        model="tip3p",
        boxSize=openmm.Vec3(BOX_NM, BOX_NM, BOX_NM) * unit.nanometer,
    )
    system = ff.createSystem(
        modeller.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
    )
    return modeller.topology, system, modeller.positions


def _strip_inner_cavity(
    topology: app.Topology,
    positions: unit.Quantity,
    radius_nm: float,
) -> tuple[app.Topology, unit.Quantity]:
    pos_nm = positions.value_in_unit(unit.nanometer)
    centre = np.asarray(CENTRE_NM, dtype=float)
    to_delete = []
    for res in topology.residues():
        o_atoms = [a for a in res.atoms() if a.element is not None and a.element.symbol == "O"]
        if not o_atoms:
            continue
        xyz = np.asarray(pos_nm[o_atoms[0].index], dtype=float)
        d = xyz - centre
        d -= BOX_NM * np.round(d / BOX_NM)
        if float(np.linalg.norm(d)) < radius_nm:
            to_delete.append(res)
    modeller = app.Modeller(topology, positions)
    modeller.delete(to_delete)
    return modeller.topology, modeller.positions


def _equilibrate_and_save(
    topology: app.Topology,
    positions: unit.Quantity,
    out_prefix: Path,
    *,
    with_wall: bool,
    platform_name: str,
    seed: int,
) -> dict[str, object]:
    ff = app.ForceField("amber14/tip3p.xml")
    system = ff.createSystem(
        topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
    )
    for force in system.getForces():
        if isinstance(force, openmm.NonbondedForce):
            force.setUseSwitchingFunction(True)
            force.setSwitchingDistance(1.0 * unit.nanometer)
            force.setUseDispersionCorrection(False)
            force.setEwaldErrorTolerance(5.0e-4)

    if with_wall:
        wall = openmm.CustomExternalForce(
            "0.5 * k_wall * step(r_wall - d) * (r_wall - d)^2; "
            "d = periodicdistance(x, y, z, x0, y0, z0)"
        )
        wall.addGlobalParameter("k_wall", K_WALL_KJ_MOL_NM2)
        wall.addGlobalParameter("r_wall", R_WALL_NM)
        wall.addGlobalParameter("x0", CENTRE_NM[0])
        wall.addGlobalParameter("y0", CENTRE_NM[1])
        wall.addGlobalParameter("z0", CENTRE_NM[2])
        for atom in topology.atoms():
            if atom.element is not None and atom.element.symbol == "O":
                wall.addParticle(atom.index, [])
        system.addForce(wall)

    integrator = openmm.LangevinMiddleIntegrator(
        TEMPERATURE_K * unit.kelvin,
        1.0 / unit.picosecond,
        TIMESTEP_FS * unit.femtoseconds,
    )
    integrator.setRandomNumberSeed(seed)
    platform = openmm.Platform.getPlatformByName(platform_name.upper())
    props = {"Precision": "mixed"} if platform_name.lower() in {"cuda", "opencl"} else {}
    context = openmm.Context(system, integrator, platform, props)
    context.setPositions(positions)
    openmm.LocalEnergyMinimizer.minimize(context, 10.0, 500)
    context.setVelocitiesToTemperature(TEMPERATURE_K * unit.kelvin, seed)
    integrator.step(10_000)  # 20 ps NVT equilibration

    state = context.getState(getPositions=True, enforcePeriodicBox=True)
    eq_pos = state.getPositions()

    # Build clean AMBER prmtop + rst7 with explicit harmonic bond/angle terms
    # (rigidWater=False, constraints=None) so ParmEd populates bond/angle types.
    ff_clean = app.ForceField("amber14/tip3p.xml")
    sys_clean = ff_clean.createSystem(
        topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=None,
        rigidWater=False,
    )
    parm = parmed.openmm.load_topology(topology, sys_clean, xyz=eq_pos)
    prmtop_path = out_prefix.with_suffix(".prmtop")
    rst7_path = out_prefix.with_suffix(".rst7")
    parm.save(str(prmtop_path), overwrite=True)
    parm.save(str(rst7_path), overwrite=True)

    # Verify Sire + add_dummy_atom round-trip cleanly.
    sr_sys = sr.load(str(prmtop_path), str(rst7_path))
    sr_dum, _, _ = add_dummy_atom(sr_sys, CENTRE_A)
    box_info = validate_sphere_fits_box(sr_dum, 4.0)
    n_waters = len(list(sr_sys["water and not property is_perturbable"].molecules()))
    return {
        "prmtop": str(prmtop_path),
        "rst7": str(rst7_path),
        "n_waters": int(n_waters),
        "min_width_A": float(box_info["minimum_width_angstrom"]),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output-dir", type=Path, required=True)
    ap.add_argument("--platform", default="cuda", choices=("cuda", "opencl", "cpu"))
    ap.add_argument("--seed", type=int, default=20261205)
    args = ap.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    base_top, _, base_pos = _build_base_box(args.seed)

    res_top, res_pos = _strip_inner_cavity(base_top, base_pos, R_WALL_NM)
    info_res = _equilibrate_and_save(
        res_top,
        res_pos,
        args.output_dir / "bulk_tip3p_restrained",
        with_wall=True,
        platform_name=args.platform,
        seed=args.seed + 1,
    )
    info_perm = _equilibrate_and_save(
        base_top,
        base_pos,
        args.output_dir / "bulk_tip3p_permeable",
        with_wall=False,
        platform_name=args.platform,
        seed=args.seed + 2,
    )
    print("Built bulk TIP3P restrained:", info_res, flush=True)
    print("Built bulk TIP3P permeable:", info_perm, flush=True)


if __name__ == "__main__":
    main()
