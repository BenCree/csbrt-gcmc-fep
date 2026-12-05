# gcmc_water_retention lab book

Directory: `/home/ben/code/projects/water-network/gcmc-miel/gcmc_water_retention`.

## 2026-11-13, stage 1: what the deposited waters actually are, before any simulation

### Why this is a new experiment

Project owner, 2026-11-13: "we want to start from xstal water and in reality its probability and
arbitrarily assigned electron density can use that plus beta factors". The question changed, not
the threshold. `gcmc_ab_targets` asked whether GCMC places waters it was never shown, hit or miss,
against a flat 1.5 A. This asks whether a method started FROM the deposited waters keeps them, with
each water weighted by its occupancy and given a tolerance from its own B-factor. Different inputs
(the deposited RCSB entries, not PLBenchmark's FEP input), a different protocol (seeded), a
different measurement (retention) and a different control (seeds with no density under them).
`gcmc_ab_targets` keeps its verdicts; the `PLAN.md` that would be edited if this came back negative
is still the water programme's, so this sits beside it under `gcmc-miel`.

### Lab-book entry, written before any file of this directory existed

1. **Question.** Stage 1: what are the deposited waters of these sites, how probable and how
   smeared is each, and is the receptor the simulation uses in the same frame as the entry they
   came from? Stage 2, which stage 1 exists to make answerable: started from those waters, does
   the method keep them?
2. **Files, rows, units.** The deposited entries 3FLY (p38), 4GIH (tyk2) and 2ZFF (thrombin),
   fetched from RCSB into `/home/ben/code/shared/data/pdb_entries`, named by each target's own
   `00_data/target.yml` and again in the HEADER of the prepared receptor; the prepared receptor and
   site SDF from `gcmc_ab_targets/data/prepared/<target>`, by absolute path and not copied. One row
   is one deposited water oxygen. The independent unit is the water for the per-water claims and
   the target for the cohort sweep.
3. **Method and the choices.** The tolerance is `u = sqrt(B / (8 pi^2))`, which is the wwPDB mmCIF
   dictionary's own definition of the B column (`_atom_site.B_iso_or_equiv`: `Bij = 8 pi^2 Uij`,
   ref. Fischer, R. X. & Tillmanns, E. (1988), Acta Cryst. C44, 775-776). Three alternatives are
   carried as columns and none is chosen: `sqrt(3) * u` (the radial displacement in three
   dimensions), `sqrt(u^2 + dpi^2)` (widened by the structure's own coordinate error, which
   PLBenchmark records as 0.12 to 0.15 A), and `2u`.
4. **Controls and known answers.** F1 and F2: the two files are in one frame. F3 and F4: each
   water's own neighbourhood did not move. L1: were these waters modelled against the ligand, which
   decides whether stage 2 can be apo. C1 and C2: has this benchmark enough site water, and any
   partially occupied site water, to carry the owner's design at all.
5. **Units.** Angstrom for distances and tolerances; B in A^2; occupancy and every fraction
   dimensionless; a count of waters is a count.
6. **Cost.** CPU seconds, local. Three HTTP fetches. No GPU, no cluster work, nothing submitted.

### Results, 17 claims: 9 agree, 7 refuted, 1 unverifiable

`results/claims.json`, `context_sha256` 7df1780800c41e71 matching `context.toml`. 12 of 12 outputs
EXECUTED and quotable. `pytest tests -q`: 11 passed. `check_bestpractices.py --severity must`: 9
failures, the same 9 as before this work, none new and none grown.

**1. The benchmark cannot carry this experiment as designed, and that is the result.** C1 is
refuted: over PLBenchmark's 15 targets the mean number of deposited waters inside an 8 A site is
**4.47, 95% bootstrap interval [3.07, 5.93] over 15 targets** (`data/cohort_sizing.csv`), against
the 9 the design needs. Nine is not invented: the exact Clopper-Pearson lower bound at n of n is
0.025^(1/n), which is 0.478 at 5 waters and 0.717 at 9, so a per-target retention claim on a cohort
below 9 cannot agree with a range starting at 0.5 whatever the method does. Only ptp1b (9) and shp2
(9) reach it; the median target holds 4; mcl1 holds none. 67 waters over all 15 targets.

**2. The occupancy half of the owner's design has nothing to weight here.** C2 is refuted at
**0.0 [0.0, 0.0] partially occupied site waters per target over 15 targets**: every one of the 67
deposited waters inside an 8 A site of this benchmark is modelled at occupancy exactly 1.00. A
weighted and an unweighted score are therefore the same number on this cohort. The estimator is
registered in `context.pending.toml` and is not reported as held or falsified.

**3. Stage 2 has to be holo, and the data say so rather than the design.** L1 agrees on p38 (5 of
5) and tyk2 (3 of 3) and is unverifiable on thrombin (4 of 5, [0.4, 1.0]): **12 of the 13 site
waters are within 4.5 A of a heavy atom of the entry's own co-crystal ligand**, at 2.65 to 4.45 A.
These waters were modelled in a pocket that held that molecule. An apo run fills the volume the
ligand occupied, so a water lost from an apo run has been displaced by the removal of the ligand
and not by the method. `gcmc_apo.py` takes `--ligand-sdf` and thira's copy has it, so holo is
available; what it needs is a per-target ligand with charges, which is a build and not a flag.

**4. The frames are shared, and the 13 site waters are seedable.** F2 agrees on all three:
**95.6, 95.8 and 97.0 per cent** of the atoms the two files both hold (matched on chain, residue
number and atom name) agree within 0.5 A. F4 agrees on all three: **every one of the 13 waters
inside the spheres sits in a neighbourhood that moved by at most 0.42 A** (0.13 to 0.42 A RMSD over
the matched heavy atoms within 5 A). So the deposited coordinates can be seeded into the prepared
receptors without superposition.

**5. The tolerances these B-factors give** are 0.63 to 0.82 A on the 13 site waters (B 31 to 53
A^2), and 0.41 to 0.92 A over the benchmark's 67 (B 13 to 67).

### Defects found, all in claims I registered

1. **F1 asked for the wrong statistic** and is refuted on all three targets at 4.69, 0.47 and
   8.30 A. It is the largest distance from a prepared C-alpha to the NEAREST entry C-alpha, and the
   two files do not hold the same residues (349 C-alpha against 347 for p38; 286 against 296, and
   two chains against three, for thrombin), so an unmatched residue is paired with whatever is
   closest and the mismatch reads as a frame error. Replaced by F2, which matches on identity.
2. **F3 read the wrong population** and is refuted on p38 and thrombin at 0.861 and 0.843 over 287
   and 159 waters. It reads every water in the entry, almost all of them on the surface where a
   side chain moved during preparation. Of the waters in the sphere, all 13 pass. Replaced by F4.
   Both notes are dated and no `claimed` value was edited.
3. **A perfectly retained water fails a naive retention claim.** A water whose displacement is
   exactly what its B-factor describes is a three-dimensional isotropic Gaussian with per-axis
   sigma u, so the share of frames within radius u is P(chi_3 <= 1) = **0.199**, within sqrt(3) u
   is 0.608 and within 2u is 0.739. A stage-2 claim of the form "at least half the frames within
   `tolerance_A`" would be refuted by a perfect method. This is pinned as a known answer in
   `tests/test_site_waters.py` before any retention claim is written.

### Decisions returned, not taken

1. **Which cohort.** 13 site waters over the three prepared targets, 67 over all 15, median 4 a
   target. The options, in order of cost: pool waters across targets with the target as a stratum
   and a sign test over waters (RULES' own prescription for this case, and the design that can
   resolve at 13 to 67 units); enlarge the radius, which at 12 A gives 240 waters over the
   benchmark but changes the question from pocket water to surface water; or change the structure
   source, which is the only route to partially occupied water.
2. **Apo or holo**, now that 12 of 13 site waters are ligand-contacting. Holo needs the entry's own
   ligand prepared per target with charges.
3. **Which tolerance.** `u` as the owner specified, or `sqrt(3) u` for a three-dimensional
   distance, or `sqrt(u^2 + dpi^2)`. All three are columns; the retention ceiling above differs by
   a factor of three between them, so this choice decides what a stage-2 range may say.
4. **Whether to fetch maps.** PDB-REDO and the EDS serve 2mFo-DFc for deposited entries and both
   answer HTTP 200 from here. A map is the only way to make the unlabelled category mean anything:
   with the model alone, a placed water with no deposited water near it is unlabelled, not a false
   positive. Cost is one HTTP fetch and a reader per entry (`gemmi` reads CCP4 maps), plus the
   decision of what density level counts as water. Not done: it is a scope decision.

## 2026-11-13, a correction to C1's stated justification, reported and not edited

**C1's threshold of nine comes from a one-sided bound, and claimcheck's interval is two-sided.**
C1's evidence text reads "the exact Clopper-Pearson lower bound at n of n is 0.025^(1/n), which is
0.478 at 5 waters and 0.717 at 9". Those two numbers are from different intervals: 0.478 is
0.025 ** (1/5), the two-sided bound `claimcheck.relate.clopper_pearson` computes and
`binomial_count` adjudicates with; 0.717 is 0.05 ** (1/9), the one-sided one. The two-sided bound
at nine is 0.664, and **the smallest cohort whose exact interval at n of n lies entirely inside
[0.5, 1.0] is six, not nine** (0.025 ** (1/6) = 0.541, 0.025 ** (1/5) = 0.478). Checked against
claimcheck's own function by the `recovery_cohort` rule of
`/home/ben/code/projects/water-network/gcmc-miel/gcmc_ab_targets`: the numerical test is its
`tests/test_recovery_cohort.py`, which asserts equality to 1e-9 and asserts the value is not
0.717, and the bounds that experiment published agree (W8_p38 reports 0.2924 at 3 of 3, which is
0.025 ** (1/3)). Its known-answer claim K4 agrees at rho = 1.000 over 200 cohort sizes but does
not settle the question on its own, because a rank correlation is 1.0 against the one-sided bound
as well; K4 and W16 there carry an `evidence.note` saying so. The two-sided sweep is
`gcmc_ab_targets/data/recovery_cohort.csv`.

**Nothing here is edited.** C1's `claimed_range` stays at [9, inf] and its verdict stands: the
benchmark holds 4.47 [3.07, 5.93] site waters a target over 15 targets, which is refuted against
nine and is also refuted against six. What changes is how far the cohort has to move, and the
three targets that have actually been run do not reach six. **At the real GCMC sphere centre,
which `site_waters.py` uses, the deposited entries hold 5, 3 and 5 site waters for p38, tyk2 and
thrombin** (`data/site_waters_in_sphere_<target>.csv`), so taking the waters from the deposited
entry is not by itself enough: it raises p38 from 3 to 5 and thrombin from 2 to 5 and still falls
short of six. `data/cohort_sizing.csv` counts from a DIFFERENT centre, the entry's own ligand
centroid, which is the only centre available for the twelve targets with no prepared receptor; at
that centre six targets reach six site waters (ptp1b 9, shp2 9, pde2 8, p38 6, pfkfb3 6, tnks2 6)
against two that reach nine. Those six would have to be recounted at a real sphere centre before
being planned on, and for p38 the two centres already disagree, 6 against 5. **Whether to register a dated
replacement claim at six is the project owner's decision**, and so is whether the radius should
move: the same table shows the counts at 6, 8, 10 and 12 A and the 10 A column reaches nine on
six targets (tnks2 18, pde2 17, pfkfb3 17, shp2 14, ptp1b 13, p38 9).
