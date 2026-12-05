#!/usr/bin/env python3
"""Minimize and run short restrained NPT equilibration on an AMBER complex for GCI."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Sequence

CSBRT_DIR = Path("/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt")
_SCRIPT_DIR = Path(__file__).resolve().parent
if CSBRT_DIR.is_dir():
    sys.path.insert(0, str(CSBRT_DIR))
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

import openmm  # noqa: E402
import sire as sr  # noqa: E402
from ev71_loch_common import (  # noqa: E402
    BAROSTAT_FREQUENCY,
    MINIMIZATION_TOLERANCE_KJ_MOL_NM,
    PRESSURE,
    SEED,
    ca_restraints,
    make_dynamics,
    randomise_velocities,
    save_physical_system,
    update_system_from_context,
    validate_physical_water_topology,
    validate_single_ligand,
)


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prmtop", type=Path, required=True)
    ap.add_argument("--rst7", type=Path, required=True)
    ap.add_argument("--out-prefix", type=Path, required=True)
    ap.add_argument("--ligand-resname", default="LIG")
    ap.add_argument("--platform", default="opencl")
    ap.add_argument("--precision", default="mixed")
    ap.add_argument("--npt-steps", type=int, default=25000)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args(argv)

    system = sr.load(str(args.prmtop.resolve()), str(args.rst7.resolve()))
    validate_physical_water_topology(system, label="NPT prep input")
    validate_single_ligand(system, args.ligand_resname)
    restraints = list(ca_restraints(system))

    dyn = make_dynamics(
        system,
        restraints=restraints,
        pressure=PRESSURE,
        barostat_frequency=BAROSTAT_FREQUENCY,
        platform=args.platform,
        precision=args.precision,
    )
    ctx = dyn.context()
    openmm.LocalEnergyMinimizer.minimize(ctx, MINIMIZATION_TOLERANCE_KJ_MOL_NM, 1000)
    randomise_velocities(ctx, args.seed)
    dyn.run(int(args.npt_steps), save_frequency=0, auto_fix_minimise=False)
    equil = update_system_from_context(system, ctx)
    # Keep multi-chain protein complexes whole (avoid splitting chains across PBC)
    from sire.legacy.IO import setCoordinates
    raw_state = ctx.getState(getPositions=True, enforcePeriodicBox=False)
    raw_pos = (raw_state.getPositions(asNumpy=True) / openmm.unit.angstrom).tolist()
    equil._system = setCoordinates(equil._system, raw_pos)
    save_physical_system(equil, args.out_prefix.resolve())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
