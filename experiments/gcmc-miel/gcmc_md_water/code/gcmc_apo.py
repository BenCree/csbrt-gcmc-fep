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
import os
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
    p.add_argument("--receptor-pdb", type=Path,
                   help="required unless --bulk-water-box-A is given")
    p.add_argument("--autobox-sdf", type=Path,
                   help="the receptor's OWN crystal ligand; used only for the sphere "
                        "centre. Required unless --bulk-water-box-A is given")
    p.add_argument("--bulk-water-box-A", type=float, default=None,
                   help="RUN THE REFERENCE CASE: no protein and no ligand, a cubic box "
                        "of water of this edge length, with the sphere at its centre. "
                        "This is the only system this sampler is used on whose answer "
                        "is known beforehand: the mean occupancy of the sphere must be "
                        "the bulk number density times the sphere volume, 0.0332 "
                        "waters/A^3 giving 71.2 waters in an 8 A sphere. Monte Carlo "
                        "best practice (Hatch 2024, Sec. 3 checklist and Sec. 12.3) "
                        "asks for the acceptance probability to be tested against a "
                        "tractable expectation, and check mc-07 records that none of "
                        "our 1,096 GCMC runs was such a test, because every one of "
                        "them places water in a protein pocket")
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
    p.add_argument("--solute", choices=("ca-restrain", "freeze", "free"),
                   default="ca-restrain",
                   help="how the protein and ligand are held. 'freeze' sets "
                        "their masses to zero, which removes them from "
                        "integration so they cannot respond to water at all; "
                        "it was the original behaviour and is kept only to "
                        "reproduce earlier runs.")
    p.add_argument("--restraint-k", type=float, default=100.0,
                   help="kJ/mol/nm^2 on each C-alpha under 'ca-restrain'. 100 "
                        "is the EV71 loch value and permits about 1.6 A RMS")
    p.add_argument("--ligand-sdf", type=Path, default=None,
                   help="include this ligand in the system and freeze it, so "
                        "the network is the HOLO one. Without it the run is "
                        "apo and water fills the ligand's own volume.")
    p.add_argument("--ligand-ff", default="openff_unconstrained-2.2.1.offxml",
                   help="the force field the 100 ns campaign used, so a holo "
                        "network and those trajectories describe one ligand")
    p.add_argument("--final-pdb", type=Path, default=None,
                   help="write the real waters inside the sphere at the end of "
                        "production, hydrogens included, in the receptor's own "
                        "frame. ghosts.pdb cannot serve: it is written before "
                        "the run and the sphere is empty in it.")
    p.add_argument("--final-includes-solute", action="store_true",
                   help="write the protein and ligand into --final-pdb as well, "
                        "so a run can be checked for whether the solute moved")
    p.add_argument("--frames", type=Path, default=None,
                   help="npz to write the per-sample water positions and "
                        "residue ids to. Omitted by default, so a run without "
                        "it is byte-identical to one from before this existed.")
    # PLAIN MD AFTER GCMC (gcmc_md_water, 2026-09-26). Ben: "GCMC equilibrate
    # C-alpha, miel after nothing, MD after nothing". After production the
    # sampler is no longer called and the C-alpha restraint is set to zero, so
    # the continuation is unrestrained MD with no insertion or deletion, in the
    # same context: loch/grand's ghost waters stay exactly as the sampler left
    # them (non-interacting) and their residue ids are written out so an
    # analysis can exclude them. Off unless --md-ps is given.
    p.add_argument("--equil-until-settled", action="store_true",
                   help="after --n-equil, add blocks until the water count is flat")
    p.add_argument("--equil-block", type=int, default=250)
    p.add_argument("--pymser-python", default="python",
                   help="interpreter with pymser, for the equilibration decision")
    p.add_argument("--n-equil-max", type=int, default=5000)
    p.add_argument("--equil-max-hours", type=float, default=48.0)
    p.add_argument("--md-ps", type=float, default=0.0,
                   help="unrestrained MD after production, in ps; 0 = none")
    p.add_argument("--md-interval-ps", type=float, default=10.0)
    p.add_argument("--md-dcd", type=Path, default=None)
    p.add_argument("--md-start-pdb", type=Path, default=None,
                   help="the full system (ghosts included) at the start of the MD")
    p.add_argument("--md-ghosts", type=Path, default=None,
                   help="JSON list of ghost water residue indices during the MD")
    p.add_argument("--md-log", type=Path, default=None)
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

    from openmm import unit, LangevinMiddleIntegrator, Platform, MonteCarloBarostat, Vec3  # noqa: F401,E501
    from openmm.app import (ForceField, Modeller, PDBFile, PME, Simulation)
    from openmmtools.integrators import BAOABIntegrator
    from pdbfixer import PDBFixer
    import grand

    a.out.parent.mkdir(parents=True, exist_ok=True)
    scratch = a.out.parent

    # --- build ------------------------------------------------------------
    t0 = time.time()
    ff = ForceField("amber14-all.xml", "amber14/tip3p.xml")

    if a.bulk_water_box_A is not None:
        # THE REFERENCE CASE. Same sampler, same acceptance, same sphere, no solute,
        # so the expected occupancy is the bulk number density times the sphere volume
        # rather than a quantity only another simulation can supply. The box is
        # solvated by edge length and not by padding, because padding is defined
        # around a solute and there is none.
        from openmm.app import Topology

        n_term = 0
        edge = float(a.bulk_water_box_A)
        if edge < 2 * (a.radius + PADDING_A):
            print(f"REFUSED: a {edge:.1f} A box puts the {a.radius:.1f} A sphere "
                  f"within {PADDING_A:.1f} A of an image; use at least "
                  f"{2 * (a.radius + PADDING_A):.1f} A", flush=True)
            return 2
        centre_A = np.full(3, edge / 2.0)
        modeller = Modeller(Topology(), [])
        modeller.addSolvent(ff, boxSize=unit.Quantity(
            Vec3(edge, edge, edge), unit.angstrom), model="tip3p")
        print(f"reference run: no protein, {edge:.1f} A cubic water box, sphere of "
              f"{a.radius:.1f} A at its centre", flush=True)
    else:
        if a.receptor_pdb is None or a.autobox_sdf is None:
            print("REFUSED: --receptor-pdb and --autobox-sdf are both required "
                  "unless --bulk-water-box-A is given", flush=True)
            return 2
        centre_A = sdf_heavy_xyz(a.autobox_sdf).mean(axis=0)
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
        modeller = Modeller(fixer.topology, fixer.positions)

    # --- HOLO MODE, and why it is a separate arm rather than a correction ---
    #
    # Run without a ligand, GCMC fills the whole pocket including the volume a
    # ligand would occupy. Deleting the waters that overlap a ligand afterwards
    # does NOT give the holo network: the survivors sit where an empty pocket
    # put them, and every bridging water that only exists because the ligand is
    # there was never placed at all. Apo and holo are different objects, so the
    # comparison needs three arms: dry, the apo network a screening workflow can
    # actually obtain before it has a pose, and the holo network.
    #
    # The ligand is frozen along with the protein by the loop below, because
    # `n_ligand_atoms` is folded into `n_protein_atoms`. That is deliberate:
    # the question is what water does around THIS pose, so the pose is held.
    n_ligand_atoms = 0
    if a.ligand_sdf is not None:
        from openff.toolkit import Molecule
        from openmmforcefields.generators import SMIRNOFFTemplateGenerator

        molecule = Molecule.from_file(str(a.ligand_sdf), allow_undefined_stereo=True)
        if isinstance(molecule, list):
            molecule = molecule[0]
        try:
            molecule.assign_partial_charges("openff-gnn-am1bcc-1.0.0.pt")
        except Exception as error:                               # noqa: BLE001
            print(f"NAGL charges unavailable ({type(error).__name__}), falling "
                  f"back to am1bcc: {str(error)[:80]}", flush=True)
            molecule.assign_partial_charges("am1bcc")
        generator = SMIRNOFFTemplateGenerator(
            molecules=molecule, forcefield=a.ligand_ff)
        ff.registerTemplateGenerator(generator.generator)
        ligand_topology = molecule.to_topology().to_openmm()
        ligand_positions = molecule.conformers[0].to_openmm()
        modeller.add(ligand_topology, ligand_positions)
        n_ligand_atoms = ligand_topology.getNumAtoms()
        print(f"holo: added {n_ligand_atoms} ligand atoms from "
              f"{a.ligand_sdf.name} with {a.ligand_ff}", flush=True)

    n_protein_atoms = modeller.topology.getNumAtoms()
    if a.bulk_water_box_A is None:
        modeller.addSolvent(ff, padding=PADDING_A * unit.angstrom, model="tip3p",
                            neutralize=True)
    else:
        # Already solvated by edge length above, and there is nothing to neutralise.
        # n_protein_atoms is 0 here, which is how mc-07 finds this run.
        n_protein_atoms = 0

    ghost_pdb = scratch / "ghosts.pdb"
    modeller.topology, modeller.positions, ghosts = grand.utils.add_ghosts(
        modeller.topology, modeller.positions, n=a.n_ghosts, pdb=str(ghost_pdb))

    system = ff.createSystem(modeller.topology, nonbondedMethod=PME,
                             nonbondedCutoff=NB_CUTOFF_A * unit.angstrom,
                             constraints=None, rigidWater=True)
    # --- HOW THE SOLUTE IS HELD, AND WHY THIS IS NOT A DETAIL ---------------
    #
    # `--solute freeze` sets every protein and ligand mass to zero, which does
    # not restrain an atom but removes it from integration entirely. That was
    # the original behaviour and it is wrong for the physics: a protein that
    # cannot move cannot respond to water, and real hydration sites are
    # stabilised by side chains turning to meet them. A frozen run therefore
    # over-counts sites that happen to fit one crystal snapshot and never finds
    # a site that opens. It also makes the equilibration question we spent an
    # evening measuring a question about water alone.
    #
    # `--solute ca-restrain` is the default and is the protocol the EV71 loch
    # work uses: a harmonic restraint on C-alpha only, k = 100 kJ/mol/nm^2,
    # which at 300 K permits about 1.6 A of RMS motion per atom. Side chains
    # and the ligand are free; the fold and the frame are held. The frame
    # matters downstream: these waters are later added to a specific receptor
    # file, and a freely drifting protein leaves them in coordinates that file
    # no longer shares, which is how an interaction energy of 2.2e11 kcal/mol
    # was produced once already.
    #
    # `--solute free` restrains nothing. Physically the most honest and the
    # least usable, because the water positions are then in the frame of
    # whatever the protein drifted into.
    if a.solute == "freeze":
        for i in range(n_protein_atoms):
            system.setParticleMass(i, 0.0 * unit.amu)
        n_restrained = 0
    elif a.solute == "ca-restrain":
        from openmm import CustomExternalForce

        restraint = CustomExternalForce(
            "k*periodicdistance(x, y, z, x0, y0, z0)^2")
        restraint.addGlobalParameter(
            "k", a.restraint_k * unit.kilojoule_per_mole / unit.nanometer ** 2)
        for name in ("x0", "y0", "z0"):
            restraint.addPerParticleParameter(name)
        positions = modeller.positions
        n_restrained = 0
        for atom in modeller.topology.atoms():
            if atom.index >= n_protein_atoms:
                break
            if atom.name == "CA" and atom.residue.name not in ("HOH", "WAT"):
                restraint.addParticle(atom.index, positions[atom.index])
                n_restrained += 1
        system.addForce(restraint)
    else:
        n_restrained = 0
    print(f"solute held as {a.solute!r}: {n_restrained} C-alpha restrained at "
          f"k = {a.restraint_k} kJ/mol/nm^2", flush=True)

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

    # --- every atom of each water residue, for writing whole molecules -----
    resid_to_atoms, resid_to_elements = {}, {}
    for res in modeller.topology.residues():
        if res.name == "HOH":
            atoms = list(res.atoms())
            resid_to_atoms[res.index] = [at.index for at in atoms]
            resid_to_elements[res.index] = [
                at.element.symbol if at.element is not None else "H" for at in atoms]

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
    # EQUILIBRATION RUNS UNTIL THE WATER NUMBER IS FLAT when --equil-until-
    # settled is given (Ben, 2026-09-26: "make sure water number is
    # equilibrated for gcmc"). After the --n-equil minimum, blocks of
    # --equil-block cycles are added until the mean count of the last block
    # differs from the block before by at most --equil-tolerance waters, the
    # same tolerance the acceptance check applies to production. The cap,
    # --n-equil-max cycles or --equil-max-hours, ends it UNSETTLED, recorded as
    # such: a capped run is never passed off as equilibrated.
    equil_counts: list[int] = []
    equil_settled, equil_drift = None, None

    def equil_cycle(cycle: int) -> None:
        sampler.move(simulation.context, a.equil_moves_per_cycle)
        simulation.step(a.equil_md_steps_per_cycle)
        n_now = len(snapshot()[0])
        equil_counts.append(n_now)
        if a.trace is not None:
            trace_phase.append("equil")
            trace_cycle.append(cycle)
            trace_count.append(n_now)

    for cycle in range(a.n_equil):
        equil_cycle(cycle)
    # The decision is pymser's (Ben, 2026-09-26: "make sure to use pymser"):
    # MSER finds t0, the start of the equilibrated region, and the ADF test asks
    # whether what follows is stationary. Settled = t0 in the first half of the
    # trace, ADF p < 0.05 after t0, and >= 50 uncorrelated samples after t0
    # (code/equil_pymser.py). pymser runs in its own environment through
    # --pymser-python, so the simulation environment is not modified.
    equil_pymser: list[dict] = []
    if a.equil_until_settled:
        import subprocess
        b = a.equil_block
        counts_file = scratch / "equil_counts.txt"
        helper = Path(__file__).resolve().parent / "equil_pymser.py"
        while True:
            np.savetxt(counts_file, np.asarray(equil_counts, float), fmt="%d")
            # The pymser environment's own libstdc++ must win over /lib64's on
            # thira, or numpy fails to import (GLIBCXX_3.4.29 not found).
            env = dict(os.environ)
            env["LD_LIBRARY_PATH"] = (str(Path(a.pymser_python).resolve().parents[1] / "lib")
                                      + ":" + env.get("LD_LIBRARY_PATH", ""))
            res = subprocess.run([a.pymser_python, str(helper), str(counts_file)],
                                 capture_output=True, text=True, env=env)
            if res.returncode != 0:
                raise RuntimeError(f"pymser failed: {res.stderr[-2000:]}")
            verdict = json.loads(res.stdout.strip().splitlines()[-1])
            equil_pymser.append(verdict)
            equil_drift = (float(np.mean(equil_counts[-b:]) - np.mean(equil_counts[-2 * b:-b]))
                           if len(equil_counts) >= 2 * b else None)
            print(f"equilibration: {len(equil_counts)} cycles; pymser t0 {verdict['t0']}, ADF p "
                  f"{verdict['pvalue']:.3g}, {verdict['uncorr_samples']:.0f} uncorrelated samples, "
                  f"mean {verdict['average']:.1f} waters -> {'settled' if verdict['settled'] else 'continue'}",
                  flush=True)
            if verdict["settled"]:
                equil_settled = True
                break
            if (len(equil_counts) + b > a.n_equil_max
                    or (time.time() - t0) / 3600.0 > a.equil_max_hours):
                equil_settled = False
                break
            for _ in range(b):
                equil_cycle(len(equil_counts))
        print(f"equilibration {'SETTLED' if equil_settled else 'NOT SETTLED (cap reached)'} after "
              f"{len(equil_counts)} cycles", flush=True)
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

    # --- the watered receptor, with hydrogens -------------------------------
    #
    # WHY THIS EXISTS. `ghosts.pdb` is written BEFORE the run, with the waters
    # in the sphere converted to ghosts, so it holds no real water there:
    # measured on 2OBF, zero oxygens inside an 8 A sphere where production
    # averaged 13.1 waters. And `sites.csv` is oxygens only. A machine-learned
    # potential handed a bare oxygen is not scoring water, and placing hydrogens
    # in an idealised geometry would put a guessed orientation at the centre of
    # any comparison that used them, when orientation is what sets the sign and
    # size of a hydrogen bond. So the molecules are written as the simulation
    # had them at the end of production.
    #
    # Waters are unwrapped onto the sphere by the same minimum-image rule
    # `snapshot` uses, so this file concatenates with the receptor PDB without
    # a transform. The box is cuboidal; a triclinic one would need
    # `MDAnalysis.lib.distances.minimize_vectors`.
    if a.final_pdb is not None:
        state = simulation.context.getState(getPositions=True,
                                            enforcePeriodicBox=True)
        pos = state.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
        ghosts_now = set(int(r) for r in sampler.getWaterStatusResids(0))
        lines, serial, resseq = [], 1, 1
        for rid, oxygen in sorted(resid_to_ox.items()):
            if rid in ghosts_now:
                continue
            delta = pos[oxygen] - centre_A
            delta -= box_A * np.round(delta / box_A)
            if np.linalg.norm(delta) > a.radius:
                continue
            shift = (centre_A + delta) - pos[oxygen]
            for index, element in zip(resid_to_atoms[rid], resid_to_elements[rid]):
                x, y, z = pos[index] + shift
                # PDB columns, and they are not negotiable: 13-16 atom name,
                # 17 altLoc, 18-20 residue name, 22 chain, 23-26 sequence. The
                # first version of this line omitted altLoc, so every residue
                # name landed one column early and read "OH " instead of "HOH".
                # Nothing raised: the file parsed, the coordinates were right,
                # and every reader that checks the residue name skipped every
                # atom, so the network came back empty rather than wrong.
                name = f" {element}{'' if element == 'O' else serial % 10}"
                lines.append(
                    "HETATM{:5d} {:<4}{:1}{:>3} {:1}{:4d}{:1}   "
                    "{:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}          {:>2}".format(
                        serial % 100000, name, " ", "HOH", "W", resseq, " ",
                        x, y, z, 1.00, 0.00, element))
                serial += 1
            resseq += 1
        lines.append("END")
        # The solute too, when asked. Without it there is no way to check that
        # `--solute ca-restrain` actually let anything move: the timing file
        # records that a restraint force was ADDED, which is not the same claim.
        if a.final_includes_solute:
            solute = []
            for atom in modeller.topology.atoms():
                if atom.index >= n_protein_atoms:
                    break
                x, y, z = pos[atom.index]
                element = (atom.element.symbol if atom.element is not None
                           else "X")
                solute.append(
                    "ATOM  {:5d} {:<4}{:1}{:>3} {:1}{:4d}{:1}   "
                    "{:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}          {:>2}".format(
                        (atom.index + 1) % 100000, f" {atom.name}"[:4], " ",
                        atom.residue.name[:3], "A",
                        int(atom.residue.id) % 10000, " ",
                        x, y, z, 1.00, 0.00, element))
            lines = solute + lines
        a.final_pdb.parent.mkdir(parents=True, exist_ok=True)
        a.final_pdb.write_text("\n".join(lines) + "\n")
        print(f"wrote {a.final_pdb}: {resseq - 1} waters, {serial - 1} atoms "
              f"inside the {a.radius:.1f} A sphere at the end of production")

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
    # --- plain MD after GCMC, unrestrained, no insertion or deletion ------
    t_md = 0.0
    if a.md_ps > 0:
        from openmm.app import DCDReporter, StateDataReporter
        dt_ps = 0.002
        n_steps = int(round(a.md_ps / dt_ps))
        interval = int(round(a.md_interval_ps / dt_ps))
        ghosts_md = sorted(int(r) for r in sampler.getWaterStatusResids(0))
        a.md_ghosts.parent.mkdir(parents=True, exist_ok=True)
        a.md_ghosts.write_text(json.dumps(ghosts_md))
        if a.solute == "ca-restrain":
            simulation.context.setParameter("k", 0.0)
        start = simulation.context.getState(getPositions=True)
        with a.md_start_pdb.open("w") as handle:
            PDBFile.writeFile(modeller.topology, start.getPositions(), handle, keepIds=True)
        # Molecules are NOT wrapped into the box, so a water's displacement is
        # continuous; the analysis superposes on C-alpha frame by frame.
        simulation.reporters.append(DCDReporter(str(a.md_dcd), interval, enforcePeriodicBox=False))
        simulation.reporters.append(StateDataReporter(str(a.md_log), interval, step=True, time=True,
                                                      potentialEnergy=True, temperature=True, speed=True))
        print(f"plain MD: {a.md_ps:g} ps unrestrained (restraint k set to 0, sampler off), "
              f"frames every {a.md_interval_ps:g} ps, {len(ghosts_md)} ghost waters excluded", flush=True)
        simulation.currentStep = 0      # frames at 10, 20, ... ps of MD, whatever GCMC ran
        t0 = time.time()
        simulation.step(n_steps)
        t_md = time.time() - t0

    timing = {
        "receptor_pdb": str(a.receptor_pdb) if a.receptor_pdb else None,
        "bulk_water_box_A": a.bulk_water_box_A,
        "sampler": a.sampler,
        "platform": a.platform,
        "n_protein_atoms": int(n_protein_atoms),
        "n_ligand_atoms": int(n_ligand_atoms),
        "solute": a.solute,
        "restraint_k_kj_mol_nm2": a.restraint_k if a.solute == "ca-restrain" else None,
        "n_restrained_ca": int(n_restrained),
        "mode": ("bulk_reference" if a.bulk_water_box_A is not None
                 else "holo" if n_ligand_atoms else "apo"),
        "ligand_sdf": str(a.ligand_sdf) if a.ligand_sdf else None,
        "ligand_ff": a.ligand_ff if a.ligand_sdf else None,
        "n_system_atoms": int(system.getNumParticles()),
        "n_terminals_added": int(n_term),
        "sphere_centre_A": [float(v) for v in centre_A],
        "sphere_radius_A": a.radius,
        "adams_B": float(sampler.B),
        "n_equil_cycles": a.n_equil,
        # RECORDED BECAUSE A CEILING CANNOT BE DETECTED WITHOUT IT. `--n-ghosts`
        # is a hard cap on insertion, and a capped run is FLAT, so every
        # equilibration test calls it converged. The only way to tell a full
        # pocket from a capped one is the peak count against the supply, and
        # the supply was not being written anywhere a checker could read it.
        "n_ghosts": int(a.n_ghosts),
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
        "equil_ps": len(equil_counts) * a.equil_md_steps_per_cycle * 0.002,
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
        "n_equil_cycles_run": len(equil_counts),
        "equil_until_settled": bool(a.equil_until_settled),
        "equil_settled": equil_settled,
        "equil_last_block_drift": equil_drift,
        "equil_pymser": equil_pymser,
        "md_ps": a.md_ps,
        "md_interval_ps": a.md_interval_ps,
        "seconds_md": round(t_md, 2),
        "seconds_total": round(time.time() - t_start, 2),
    }
    a.timing.parent.mkdir(parents=True, exist_ok=True)
    a.timing.write_text(json.dumps(timing, indent=2))
    print(json.dumps(timing, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
