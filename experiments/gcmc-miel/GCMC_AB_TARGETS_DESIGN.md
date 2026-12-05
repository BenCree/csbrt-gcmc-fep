# GCMC A/B across the bench targets, binding mode against predicted waters, and Euphemia's water prediction

Design written 2026-11-12 from Ben's instruction. Nothing here has been run. It extends the existing
`gcmc_ab` experiment in this directory from one system to the bench targets used by
`/home/ben/code/projects/targets/cry1/experiments/hidden_hit_bench` (p38 and tyk2 now, all 23
PLBenchmark and Merck targets when the bench scales).

## What the existing A/B already found

`gcmc_ab/results/claims.json`, on the system it was run on:

- **G1 refuted**: GCMC DOES reorder. The rank correlation between the GCMC and the dry arm is
  0.670 [0.435, 0.833] over 119 rows, against a claimed 1.0. Whatever GCMC changes, it is not nothing.
- **G3 refuted** (0.597 [0.340, 0.795], 44) and **G4 control agrees** (0.031 [-0.224, 0.272], 44), so
  the design resolves what it should.
- **G2 agrees** but on 6 rows with an interval of [0, 1.0], which is to say it shows nothing.

So the question is not whether the water treatment changes the answer. It does. The question is
whether it changes it in the right direction, and that is what the bench targets can settle, because
there the right answer is known.

## The three questions, made precise

**A. Does the water treatment improve the ranking, per target?** Four arms, the same ligands and the
same docking box in each, paired by ligand:

| arm | waters |
|---|---|
| dry | none |
| crystal | the deposited waters of that structure |
| gcmc | GCMC-placed waters |
| equilibrated | waters from an MD equilibration, with the equilibration period discarded before any frame is used |

The claim per target is the AUC of each arm against the matched decoys (the `roc_auc` estimator added
to claimcheck on 2026-11-12), and the paired difference between arms over ligands. Never pooled
across targets. The dry arm is the standard every other arm has to beat, and a random water placement
is the control: waters dropped at random positions in the pocket must not improve anything.

**B. Does binding mode correlate with predicted waters?** Made measurable as: for each docked pose,
the overlap between the pose and the predicted water sites it displaces, against whether the pose is
right (RMSD to the crystal pose, which these targets have) and against the error in the predicted
affinity. The prediction is that a pose which displaces a water the method calls unhappy is more
likely to be correct, and a pose which displaces a happy one less likely. The control is the same
overlap computed against water sites from a shuffled pocket, which must show nothing. This is a
claim about poses, resampling unit the ligand, scored per target.

**C. How much does equilibration change it?** The same A/B with the equilibrated arm, plus the
sensitivity the rules demand: the answer is reported against how much of the trajectory was discarded,
because not discarding the equilibration period reversed the sign of every autocorrelation descriptor
in an earlier experiment. One water set per replicate, and the per-replicate spread reported beside
the ligand bootstrap.

## Euphemia's water prediction, read from the source

`/home/ben/code/rea/euphemia/szmap.py`, 432 lines, is a reimplementation of the SZMAP idea and is not
OpenEye's SZMAP. What it actually computes, at a grid point:

- a clash test, rejecting a point whose distance to any receptor atom is below `0.65 * (r_atom + 1.40)`;
- the oxygen Lennard-Jones term plus the Coulomb term for a TIP3P oxygen charge of -0.834 e, with the
  LJ sum clipped to [-6, 8] kcal/mol;
- M orientations of the two hydrogens (OH 0.9572 A, HOH 104.52 degrees, q_H +0.417 e), the energy of
  each, a Boltzmann average at kT = 0.5924 kcal/mol, and an orientational entropy penalty
  `kT * sum(p ln(M p))`, which is zero for a freely rotating water and positive for a constrained one.

So it is a rigid-water, fixed-charge, single-point estimate of how comfortable a water is at a point,
with an orientational entropy term and no explicit solvent, no sampling and no neighbouring waters.
That is a different quantity from a GCMC occupancy, which comes from sampling insertions and deletions
at a chemical potential and reports whether a site is occupied in equilibrium.

**How to find out whether it is useful, rather than assuming:** run it on the same pockets as GCMC and
ask whether its favourable points agree with the GCMC-occupied sites (a claim: overlap of the two site
sets, with a shuffled-pocket control), and whether either predicts the crystal water positions, which
are the known answer. It has no demonstrated utility anywhere in this repository and is unaudited, so
it enters as a candidate arm beside GCMC, not as a replacement for it, and it is dropped if the
crystal waters do not come out of it.

## Cost, before anything is committed

Unpriced. GCMC and MD equilibration per target per arm must be measured on one target first, as
docking was, and the number brought back before the full set. The docking of the bench cost 8.94
GPU-hours for 2,162 compounds; MD at the lab's measured 4.05 GPU-hours per ligand would dwarf that, so
the equilibrated arm runs on the shortlist, not on the library.
