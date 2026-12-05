#!/usr/bin/env python
"""Grand canonical Monte Carlo water placement in one rigid receptor, ligand-free.

    python gcmc_apo.py --receptor-pdb <prepared.pdb> --autobox-sdf <crystal_ligand.sdf> \
        --out data/gcmc/<receptor>/sites.csv --timing data/gcmc/<receptor>/timing.json \
        --radius 8.0 --n-equil 50 --n-prod 250 --seed 20260910

THE QUESTION THIS SERVES
------------------------
FINDINGS section 66 (job 67952, 2,200 cells, artifacts in `results/q41/near/`)
measured that the receptor's own deposited crystal waters make rigid gnina
docking WORSE by 7.6 pp top-1 under 2 A, CI [-11.3, -4.2] resampling 200
ligands. Self-docking barely moved, 89.5% to 89.0%, so the damage is
off-diagonal: waters whose positions were fixed by ONE ligand obstruct a
DIFFERENT ligand. Per-ligand water placement is the repair that mechanism
predicts, and it has never been tested.

WHY THE PLACEMENT IS APO, AND WHY THAT IS NOT A SHORTCUT
--------------------------------------------------------
This script places waters with NO ligand in the system. The per-ligand step
happens afterwards, in `select_waters.py`, which displaces sites that the
DOCKED pose overlaps. Splitting it this way is what makes the experiment
affordable (one GCMC run per receptor, not one per cell) and it is also the only
form a virtual screening tool could deploy: a library of 10^5 compounds cannot
carry 10^5 GCMC simulations.

It costs one thing and the report must say so: the waters cannot reorganise in
response to the ligand, only be displaced by it. Ligand-induced reorganisation
is out of scope for this measurement.

WHAT INFORMATION ENTERS, AND WHAT IS KEPT OUT
---------------------------------------------
IN: the receptor's own coordinates, and the centroid of the receptor's own
crystal ligand, used solely to place the GCMC sphere. That centroid is the same
object that already defines gnina's `--autobox_ligand` in job 66901, so it adds
no information the dry baseline did not have.

OUT: the docked ligand entirely. No query ligand, no query ligand's crystal
pose, no envelope drawn around either. Section 64 flagged the weaker form of
this leak, water selection keyed to a crystal ligand's position while the metric
is RMSD to a crystal ligand, and a sphere about the autobox centroid is not a
ligand-shaped envelope.

THE PROTEIN IS FROZEN, ON PURPOSE
----------------------------------
Every protein atom gets mass zero, so only water moves. gnina docks into a rigid
receptor, so the waters must equilibrate in exactly the geometry gnina will see;
letting the protein relax would place waters in a structure that is then thrown
away. It also means bond constraints are unnecessary for the protein (a frozen
atom does not integrate), so the system is built with `constraints=None` and
`rigidWater=True`, and a 2 fs step is carried by rigid water alone.

METHOD. `grand` 1.1.0 (Samways, Bruce Macdonald and Essex, J Chem Inf Model
60:4436, 2020), amber14 with TIP3P, PME at a 10 A cutoff, 300 K, an 8 A GCMC
sphere at the Adams value grand computes from the default excess chemical
potential of -6.09 kcal/mol and a standard volume of 30.345 A^3. Instantaneous
insertion and deletion moves interleaved with short molecular dynamics, which is
`StandardGCMCSphereSampler`.

THE SAMPLER WAS CHOSEN ON A MEASUREMENT, NOT A PREFERENCE. Non-equilibrium
candidate moves cost 0.70 to 4.76 s each here against 0.013 s for an
instantaneous one, a factor of 55 to 366, and almost all of that is `grand`
synchronising the GPU once per perturbation step rather than the dynamics
itself. Twenty NCMC moves accepted none; two thousand instantaneous ones
accepted eight, 0.4%. Per unit of wall time the instantaneous sampler therefore
accepts far more, which is what determines whether the water count converges,
so the protocol is many cheap moves rather than few expensive ones.

THE EQUILIBRATION CHECK THAT CAN FAIL. `mean_waters_first_half` against
`mean_waters_second_half` in the timing file: a pocket still filling shows a
rising count between the halves of production, and nothing else recorded here
would notice.

WHAT ONE ROW OF THE OUTPUT MEANS
--------------------------------
One hydration site. `x`, `y`, `z` are the mean position in angstroms of a
cluster of water oxygens observed inside the sphere, in the receptor's own
deposited frame, so the coordinates can be appended to the receptor PDB with no
transform. `occupancy` is the fraction of production samples in which that
cluster held a water: 1.0 means a water was there every time it was looked at.
Clustering is average-linkage hierarchical at a 2.4 A cutoff with pairs from the
same sample held at infinite distance, which is grand's own rule and forbids two
waters of one sample joining one site, so occupancy cannot exceed 1.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

#: Waters closer than this to each other, across DIFFERENT samples, are one
#: hydration site. 2.4 A is grand's own default in `cluster_waters`.
CLUSTER_CUTOFF = 2.4
#: Solvent padding around the protein. The GCMC sphere is 8 A, so the box only
#: has to be large enough that the sphere is nowhere near an image.
PADDING_A = 9.0
#: Nonbonded cutoff. 10 A with PME.
NB_CUTOFF_A = 10.0


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--receptor-pdb", required=True, type=Path)
    p.add_argument("--autobox-sdf", required=True, type=Path,
                   help="the receptor's OWN crystal ligand; used only for the sphere centre")
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--timing", required=True, type=Path)
    p.add_argument("--radius", type=float, default=8.0)
    p.add_argument("--n-ghosts", type=int, default=30)
    p.add_argument("--n-equil", type=int, default=100,
                   help="GCMC/MD cycles discarded before sampling")
    p.add_argument("--n-prod", type=int, default=250,
                   help="GCMC/MD cycles sampled; one water snapshot per cycle")
    p.add_argument("--equil-moves-per-cycle", type=int, default=50)
    p.add_argument("--equil-md-steps-per-cycle", type=int, default=1000)
    p.add_argument("--moves-per-cycle", type=int, default=20)
    p.add_argument("--md-steps-per-cycle", type=int, default=400)
    p.add_argument("--n-pert-steps", type=int, default=49)
    p.add_argument("--n-prop-steps", type=int, default=20)
    p.add_argument("--sampler", choices=["ncmc", "standard"], default="standard")
    p.add_argument("--platform", default="CUDA")
    p.add_argument("--seed", type=int, default=20260910)
    p.add_argument("--trace", type=Path, default=None,
                   help="csv to write the water count at every equilibration "
                        "and production cycle to. This is what says how long "
                        "equilibration needs to be, rather than whether the "
                        "length used was enough.")
    p.add_argument("--frames", type=Path, default=None,
                   help="npz to write the per-sample water positions and "
                        "residue ids to. Omitted by default, so a run without "
                        "it is byte-identical to one from before this existed.")
    return p.parse_args(argv)


def sdf_heavy_xyz(sdf: Path) -> np.ndarray:
    """Heavy-atom coordinates from a V2000 SDF, first record only.

    Parsed by column rather than with RDKit so this file has no chemistry
    dependency: the only thing wanted is a centroid.
    """
    lines = sdf.read_text().splitlines()
    n_atoms = int(lines[3][:3])
    xyz = []
    for ln in lines[4:4 + n_atoms]:
        if ln[31:34].strip() == "H":
            continue
        xyz.append([float(ln[0:10]), float(ln[10:20]), float(ln[20:30])])
    if not xyz:
        raise ValueError(f"{sdf}: no heavy atoms")
    return np.asarray(xyz, dtype=float)


def cluster_sites(coords, sample_ids, n_samples: int,
                  cutoff: float = CLUSTER_CUTOFF):
    """Average-linkage clustering of water oxygens into hydration sites.

    `coords` are angstrom positions, `sample_ids` says which production sample
    each came from. Pairs from the SAME sample are given an effectively infinite
    distance so they can never merge, which is grand's rule and is what makes
    occupancy a fraction rather than a count: a site holds at most one water per
    sample, so occupancy cannot exceed 1.

    The distances are held in scipy's condensed form throughout. A square matrix
    would be 450 MB at 7,500 observations and is not needed: the same-sample
    pairs are a small block-diagonal set, written directly into the condensed
    array by index.

    Returns (centres, occupancies, n_obs), sorted by occupancy descending.
    """
    from scipy.cluster import hierarchy
    from scipy.spatial.distance import pdist

    xyz = np.asarray(coords, dtype=float).reshape(-1, 3)
    sid = np.asarray(sample_ids, dtype=int).reshape(-1)
    n = len(xyz)
    if n == 0:
        return np.zeros((0, 3)), np.zeros(0), np.zeros(0, dtype=int)
    if n == 1:
        return xyz, np.array([1.0 / n_samples]), np.array([1])

    d = pdist(xyz)
    # Condensed index of (i, j) with i < j.
    for s in np.unique(sid):
        idx = np.flatnonzero(sid == s)
        if len(idx) < 2:
            continue
        i, j = np.triu_indices(len(idx), k=1)
        ii, jj = idx[i], idx[j]
        d[(n * ii - ii * (ii + 1) // 2 + jj - ii - 1)] = 1e8

    tree = hierarchy.linkage(d, method="average")
    labels = hierarchy.fcluster(tree, t=cutoff, criterion="distance")

    centres, occs, nobs = [], [], []
    for lab in np.unique(labels):
        sel = labels == lab
        centres.append(xyz[sel].mean(axis=0))
        nobs.append(int(sel.sum()))
        occs.append(sel.sum() / n_samples)
    order = np.argsort(occs)[::-1]
    return (np.asarray(centres)[order], np.asarray(occs)[order],
            np.asarray(nobs, dtype=int)[order])


def main(argv=None) -> int:
    a = parse_args(argv)
    t_start = time.time()

    from openmm import unit, LangevinMiddleIntegrator, Platform, MonteCarloBarostat  # noqa: F401
    from openmm.app import (ForceField, Modeller, PDBFile, PME, Simulation)
    from openmmtools.integrators import BAOABIntegrator
    from pdbfixer import PDBFixer
    import grand

    a.out.parent.mkdir(parents=True, exist_ok=True)
    scratch = a.out.parent

    centre_A = sdf_heavy_xyz(a.autobox_sdf).mean(axis=0)

    # --- build ------------------------------------------------------------
    t0 = time.time()
    fixer = PDBFixer(filename=str(a.receptor_pdb))
    fixer.findMissingResidues()
    # Only terminal groups are ever added. A missing LOOP would move atoms the
    # docking baseline did not have, so internal gaps are refused rather than
    # modelled: the receptor gnina saw and the receptor the waters see must be
    # the same molecule.
    if fixer.missingResidues:
        print(f"REFUSED {a.receptor_pdb.name}: {len(fixer.missingResidues)} missing "
              f"internal residues", flush=True)
        return 2
    fixer.findMissingAtoms()
    n_term = len(fixer.missingTerminals)
    fixer.addMissingAtoms()

    ff = ForceField("amber14-all.xml", "amber14/tip3p.xml")
    modeller = Modeller(fixer.topology, fixer.positions)
    n_protein_atoms = modeller.topology.getNumAtoms()
    modeller.addSolvent(ff, padding=PADDING_A * unit.angstrom, model="tip3p",
                        neutralize=True)

    ghost_pdb = scratch / "ghosts.pdb"
    modeller.topology, modeller.positions, ghosts = grand.utils.add_ghosts(
        modeller.topology, modeller.positions, n=a.n_ghosts, pdb=str(ghost_pdb))

    system = ff.createSystem(modeller.topology, nonbondedMethod=PME,
                             nonbondedCutoff=NB_CUTOFF_A * unit.angstrom,
                             constraints=None, rigidWater=True)
    # Freeze the protein. Zero mass removes the atom from integration entirely,
    # so the waters equilibrate in the deposited geometry gnina will dock into.
    for i in range(n_protein_atoms):
        system.setParticleMass(i, 0.0 * unit.amu)

    integrator = BAOABIntegrator(300 * unit.kelvin, 1.0 / unit.picosecond,
                                 0.002 * unit.picoseconds)
    if a.sampler == "ncmc":
        sampler = grand.samplers.NonequilibriumGCMCSphereSampler(
            system=system, topology=modeller.topology,
            temperature=300 * unit.kelvin, integrator=integrator,
            nPertSteps=a.n_pert_steps, nPropStepsPerPert=a.n_prop_steps,
            sphereRadius=a.radius * unit.angstrom,
            sphereCentre=centre_A * unit.angstrom,
            ghostFile=str(scratch / "ghosts.txt"),
            log=str(scratch / "gcmc.log"), overwrite=True)
    else:
        sampler = grand.samplers.StandardGCMCSphereSampler(
            system=system, topology=modeller.topology,
            temperature=300 * unit.kelvin,
            sphereRadius=a.radius * unit.angstrom,
            sphereCentre=centre_A * unit.angstrom,
            ghostFile=str(scratch / "ghosts.txt"),
            log=str(scratch / "gcmc.log"), overwrite=True)

    platform = Platform.getPlatformByName(a.platform)
    props = {"Precision": "mixed"} if a.platform in ("CUDA", "OpenCL") else {}
    # The NCMC sampler owns a CompoundIntegrator holding both the equilibrium
    # integrator and its own non-equilibrium one, and switches between them per
    # move. Handing the Simulation the bare integrator leaves the NCMC one bound
    # to no context, which fails on the first deletion attempt rather than at
    # setup.
    md_integrator = (sampler.compound_integrator if a.sampler == "ncmc"
                     else integrator)
    simulation = Simulation(modeller.topology, system, md_integrator, platform, props)
    simulation.context.setPositions(modeller.positions)
    np.random.seed(a.seed)
    simulation.context.setVelocitiesToTemperature(300 * unit.kelvin, a.seed)
    simulation.context.setPeriodicBoxVectors(*modeller.topology.getPeriodicBoxVectors())
    simulation.minimizeEnergy()
    sampler.initialise(simulation.context, ghosts)
    t_build = time.time() - t0

    # --- water oxygen index per residue, built once -------------------------
    resid_to_ox = {}
    for res in modeller.topology.residues():
        if res.name == "HOH":
            for at in res.atoms():
                if at.element is not None and at.element.symbol == "O":
                    resid_to_ox[res.index] = at.index
                    break

    box_A = np.array(modeller.topology.getPeriodicBoxVectors()
                     .value_in_unit(unit.angstrom)).diagonal()

    def snapshot() -> tuple[np.ndarray, np.ndarray]:
        """Oxygen positions AND residue ids of REAL waters inside the sphere.

        The residue id is the water MOLECULE's identity, and it is returned
        because occupancy alone cannot tell a structured water from bulk solvent
        crossing a density maximum. `ev71_water_network` measured the difference
        on this project's own data: HS004 is wet 82 percent of the time by ONE
        molecule, HS025 is wet 49 percent of the time by 490 DIFFERENT ones, and
        no occupancy number separates them. Keeping the id costs one array and
        makes residence time computable afterwards.

        Ghost waters are non-interacting and can sit anywhere, so they are
        excluded by residue id rather than by geometry. Everything else is real
        and is kept if its oxygen is inside the sphere.

        The positions are wrapped into the primary box, and this protein has
        atoms at negative coordinates, so a pocket water can be recorded a whole
        box length from the sphere centre. The separation is therefore taken by
        minimum image, which is grand's own rule for the same test, and the
        returned coordinate is unwrapped back onto the sphere so it can be
        appended to the receptor PDB with no transform. The box is cuboidal, so
        a per-axis correction is exact; a triclinic one would need
        `MDAnalysis.lib.distances.minimize_vectors` (FINDINGS 295).
        """
        state = simulation.context.getState(getPositions=True, enforcePeriodicBox=True)
        pos = state.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        ghosts_now = set(int(r) for r in sampler.getWaterStatusResids(0))
        pairs = [(rid, ox) for rid, ox in resid_to_ox.items()
                 if rid not in ghosts_now]
        keep = [ox for _, ox in pairs]
        resids = np.asarray([rid for rid, _ in pairs], dtype=int)
        xyz = pos[np.asarray(keep, dtype=int)]
        delta = xyz - centre_A
        delta -= box_A * np.round(delta / box_A)
        inside = np.linalg.norm(delta, axis=1) <= a.radius
        return (centre_A + delta)[inside], resids[inside]

    # --- equilibration -----------------------------------------------------
    # THE COUNT IS RECORDED PER CYCLE WHEN ASKED, because `n_equil` was chosen
    # once and never measured. The existing check compares the halves of
    # PRODUCTION, which can only say afterwards that equilibration was too
    # short; it cannot say how short. On the 15 PLA15 proteins every structure
    # drifted upward, +0.24 to +5.46 waters, under the 120 ps that left A71EV2A
    # near +1.0, so the number needs measuring rather than lengthening until the
    # check passes. One getState per 1,000 MD steps is the whole cost.
    trace_phase: list[str] = []
    trace_cycle: list[int] = []
    trace_count: list[int] = []

    t0 = time.time()
    for cycle in range(a.n_equil):
        sampler.move(simulation.context, a.equil_moves_per_cycle)
        simulation.step(a.equil_md_steps_per_cycle)
        if a.trace is not None:
            trace_phase.append("equil")
            trace_cycle.append(cycle)
            trace_count.append(len(snapshot()[0]))
    t_equil = time.time() - t0

    # --- production --------------------------------------------------------
    t0 = time.time()
    coords: list[np.ndarray] = []
    sample_ids: list[int] = []
    n_in_sphere: list[int] = []
    water_ids: list[int] = []
    for s in range(a.n_prod):
        sampler.move(simulation.context, a.moves_per_cycle)
        simulation.step(a.md_steps_per_cycle)
        xyz, resids = snapshot()
        n_in_sphere.append(len(xyz))
        if a.trace is not None:
            trace_phase.append("prod")
            trace_cycle.append(s)
            trace_count.append(len(xyz))
        for row, rid in zip(xyz, resids):
            coords.append(row)
            sample_ids.append(s)
            water_ids.append(int(rid))
    t_prod = time.time() - t0

    # --- sites -------------------------------------------------------------
    t0 = time.time()
    centres, occs, nobs = cluster_sites(coords, sample_ids, a.n_prod)
    t_cluster = time.time() - t0

    # THE PER-SAMPLE RECORD. `sites.csv` is a mean position and a fraction, and
    # neither can answer how long a water stayed, how many different molecules
    # passed through, or whether two sites are ever wet together. Those are the
    # dynamics, they cost one array each, and they were being thrown away at the
    # end of this loop. Written only when `--frames` is given, so a run without
    # it produces exactly the bytes it produced before.
    if a.frames is not None:
        a.frames.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            a.frames,
            sample=np.asarray(sample_ids, dtype=np.int32),
            resid=np.asarray(water_ids, dtype=np.int32),
            xyz=np.asarray(coords, dtype=np.float32),
            site_centres=np.asarray(centres, dtype=np.float32),
            n_in_sphere=np.asarray(n_in_sphere, dtype=np.int32),
            n_samples=np.int32(a.n_prod),
            cluster_cutoff=np.float32(CLUSTER_CUTOFF),
            sphere_centre=np.asarray(centre_A, dtype=np.float32),
            sphere_radius=np.float32(a.radius),
        )

    if a.trace is not None:
        a.trace.parent.mkdir(parents=True, exist_ok=True)
        with a.trace.open("w") as fh:
            fh.write("phase,cycle,n_waters_in_sphere,ps_per_cycle\n")
            for phase, cycle, count in zip(trace_phase, trace_cycle, trace_count):
                steps = (a.equil_md_steps_per_cycle if phase == "equil"
                         else a.md_steps_per_cycle)
                fh.write(f"{phase},{cycle},{count},{steps * 0.002:.3f}\n")

    n_acc = int(getattr(sampler, "n_accepted", 0))
    n_moves = int(getattr(sampler, "n_moves", 0))

    # The accepted-move count travels in the DATA, on every row, not only in a
    # log. At the acceptance rates measured here a later reader has to be able
    # to ask "was this grand canonical sampling or was this molecular dynamics"
    # from the table itself, and a run whose exchange barely operated must not
    # look identical to one whose exchange worked.
    with a.out.open("w") as fh:
        fh.write("site_id,x,y,z,occupancy,n_obs,dist_to_centre,"
                 "gcmc_moves_accepted,gcmc_moves_attempted\n")
        for i, (c, o, n) in enumerate(zip(centres, occs, nobs), start=1):
            fh.write(f"HS{i:03d},{c[0]:.4f},{c[1]:.4f},{c[2]:.4f},"
                     f"{o:.6f},{int(n)},{np.linalg.norm(c - centre_A):.4f},"
                     f"{n_acc},{n_moves}\n")
    timing = {
        "receptor_pdb": str(a.receptor_pdb),
        "seed": int(a.seed),
        "sampler": a.sampler,
        "platform": a.platform,
        "n_protein_atoms": int(n_protein_atoms),
        "n_system_atoms": int(system.getNumParticles()),
        "n_terminals_added": int(n_term),
        "sphere_centre_A": [float(v) for v in centre_A],
        "sphere_radius_A": a.radius,
        "adams_B": float(sampler.B),
        "n_equil_cycles": a.n_equil,
        "n_prod_cycles": a.n_prod,
        "moves_per_cycle": a.moves_per_cycle,
        "md_steps_per_cycle": a.md_steps_per_cycle,
        # NCMC-only parameters. Recorded as null under the instantaneous
        # sampler, because a number here would tell a later reader that a
        # non-equilibrium protocol ran when none did.
        "n_pert_steps": a.n_pert_steps if a.sampler == "ncmc" else None,
        "n_prop_steps": a.n_prop_steps if a.sampler == "ncmc" else None,
        "equil_moves_per_cycle": a.equil_moves_per_cycle,
        "equil_md_steps_per_cycle": a.equil_md_steps_per_cycle,
        "equil_ps": a.n_equil * a.equil_md_steps_per_cycle * 0.002,
        "production_ps": a.n_prod * a.md_steps_per_cycle * 0.002,
        "gcmc_moves_attempted": n_moves,
        "gcmc_moves_accepted": n_acc,
        "acceptance_rate": (n_acc / n_moves) if n_moves else float("nan"),
        "mean_waters_in_sphere": float(np.mean(n_in_sphere)) if n_in_sphere else 0.0,
        "sd_waters_in_sphere": float(np.std(n_in_sphere)) if n_in_sphere else 0.0,
        # Drift between the two halves of production is the equilibration
        # check that can actually fail: a pocket still filling shows a rising
        # water count, and no other diagnostic here would notice.
        "mean_waters_first_half": float(np.mean(n_in_sphere[:len(n_in_sphere)//2])),
        "mean_waters_second_half": float(np.mean(n_in_sphere[len(n_in_sphere)//2:])),
        "n_sites": int(len(occs)),
        "n_sites_occ_ge_0p5": int((occs >= 0.5).sum()),
        "seconds_build": round(t_build, 2),
        "seconds_equil": round(t_equil, 2),
        "seconds_production": round(t_prod, 2),
        "seconds_cluster": round(t_cluster, 2),
        "seconds_total": round(time.time() - t_start, 2),
    }
    a.timing.parent.mkdir(parents=True, exist_ok=True)
    a.timing.write_text(json.dumps(timing, indent=2))
    print(json.dumps(timing, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
