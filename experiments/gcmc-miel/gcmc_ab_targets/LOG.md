# gcmc_ab_targets lab book

Directory: `/home/ben/code/projects/water-network/gcmc-miel/gcmc_ab_targets`.
This file did not exist before 2026-11-13; the registration of the stage-1 claims is in
`README.md` and in `context.toml`'s own header, and the entry below was written in the session
reply before the analysis rule was written, as the rules require.

## 2026-11-13, amendment 1 and the analysis of thira job 107450

### Lab-book entry, written before any number below existed

1. **Question.** Does the GCMC run place water where the crystallographer deposited it, in p38,
   tyk2 and thrombin separately, and were the three runs grand canonical sampling at all?
   Recovery of the deposited waters by the sites at occupancy >= 0.5, above a count-matched
   accessible random control and above the polar-contact standard on most waters, says the
   placement carries information; at or below either says the GCMC arm of the water A/B must not
   be built on it. If the accepted exchange count cannot cover the total variation of the water
   count over production, the fluctuation is water diffusing across a sphere boundary fixed in
   space and not exchange, and what was sampled is molecular dynamics with a grand canonical move
   that rarely fired.
2. **Files, rows, independent units.** `/work/ben/gcmc_ab_targets/runs/<target>/{sites.csv,
   timing.json, trace.csv, waters_final.pdb}` from thira job 107450, fetched by the `fetch` rule
   to `data/runs`; the deposited waters from
   `/home/ben/code/shared/data/fepbench/plbenchmark/data/<target>/01_protein/crd/protein.pdb`;
   `data/prepared/<target>/{receptor.pdb, site.sdf}`, the files the run itself was given, which
   carry no HOH or WAT record at all (`tests/test_water_tables.py` asserts both halves of that).
   The independent unit is the deposited water for recovery, the GCMC site for the occupancy
   claims, and the run for cost and exchange. Three targets are three pockets and are never
   pooled.
3. **Method and the choices that could have gone differently.** Every geometric and statistical
   function is one this repository already had (listed in the script docstring and below). The
   choices: the 1.5 A cutoff (registered for W2; the siblings' 1.4 A carried as a column), the
   0.5 occupancy floor (the run receipt's own `n_sites_occ_ge_0p5`; 0.2, `placement.NOISE_FLOOR`,
   carried as a column), uniform-in-sphere against accessible-volume control, and keeping the
   sites inside the crystal ligand's volume.
4. **Controls.** Random: count-matched accessible points, 200 seeded draws, paired per water
   (W12, W13). Standard: `placement.polar_standard`, same count, no simulation (W14). Known
   answers: occupancy against n_obs / n_prod_cycles (K2), the deposited waters sit on the prepared
   receptor (K1), each run's sites, receipt and input SDF describe one target (K3), and the
   deposited waters used as their own prediction give F1 = 1 (in `data/placement_summary.csv`).
   Degenerate cases are in `tests/`.
5. **Units.** Angstrom; a recovery fraction is a share of ONE target's deposited waters inside the
   8 A sphere; occupancy is the share of the 500 production cycles in which a site held a water;
   GPU-hours are wall clock on one card; drift is in waters.
6. **Cost.** CPU seconds, local, deterministic. No new cluster work; job 107450 was neither
   resubmitted nor cancelled.

### Registration receipts

- Stage 1, 8 claims, `context.toml` sha256
  `354a6f929230e4053b5447aa0a230661d5bb68388c6e31f31b6d23db0af10a6f`, kept byte for byte at
  `data/context.stage1.toml.bak`.
- Amendment 1, 30 more claims (38 in all) plus six `evidence.note` lines on W2 and W3, registered
  before `scripts/water_tables.py` was rewritten and before any recovery number existed.
- Amendment 2, 3 more claims (41 in all: `W15_<target>`) plus six more `evidence.note` lines, on
  W12 and W13, registered after the first run of the analysis and before `p_random_recovered` was
  read, because W12's column turned out to be 0 by construction. `context.toml` sha256 after it,
  `419a8aeca7ee683e...`, which is the `context_sha256` recorded in `results/claims.json`.
- One edit to `context.toml` (the six W2 and W3 notes for tyk2 and thrombin) was applied with a
  `python3` heredoc rather than an editor, which is a text edit and computes nothing, but the
  house rule says no bare Python and it is disclosed here rather than left unsaid.
- **What had been seen before amendment 1 was written**, so that no claim is called blind that is
  not: each run's `timing.json` and the row counts of `sites.csv`. W5 and W10 are therefore NOT
  blind and say so in their own evidence text; both were expected to be refuted and are registered
  so that the refutation is adjudicated rather than asserted in prose.

### What ran

`snakemake -c4 all` in this directory: `fetch`, then `water_tables`, then claimcheck's
`check_claims`, `belief`, `croissant`, `graph` and `dcat`. 15 of 15 outputs are EXECUTED and
quotable (`python -m claimcheck.grading .`). `pytest tests -q`: 31 passed.
`check_bestpractices.py --severity must`: 9 failures, the same 9 as before this work started, none
new and none grown. 41 claims adjudicated: 10 agree, 2 refuted, 29 unverifiable.

### Results

**Cost (W1, agrees).** 0.931 GPU-hours a receptor, 95% bootstrap interval [0.565, 1.304] over 3
runs, from `data/gcmc_cost.csv`: thrombin 0.565 h, tyk2 0.925 h, p38 1.304 h, each on one NVIDIA
RTX 4000 Ada Generation card (p38 and thrombin on node k0, tyk2 on k1, read from
`/work/ben/gcmc_ab_targets/logs/gcmc_107450_*.out`). The A/B's GCMC arm costs about a GPU-hour a receptor, which is the number `PLAN.md`
carries as NOT MEASURED. Every run settled under pymser (W4 agrees, 3 of 3).

**The exchange did not operate (W10, REFUTED, 0 of 3 runs).** 13 to 21 insertion and deletion
moves were accepted of 35,000 attempted (0.04 to 0.06 per cent), against a total variation of the
production water count of 670 to 844 waters: 13 of 670, 18 of 844 and 21 of 696, so the accepted
exchanges over the WHOLE run could account for at most 1.9 to 3.0 per cent of the movement of N
during production alone. The sphere filled and emptied by water crossing a boundary fixed in
space. These networks are, to a first approximation, the hydration an MD run would have given; the
grand canonical part of the method barely fired. The criterion is `bestpractices/monte_carlo.py`'s
`mc-05` (Hatch et al., LiveCoMS 6(1):3289, Sec. 7.2), written out here to its definition rather
than imported, because the registry is a separate instrument with its own baseline. The same
counts also fall short of `mc-03`'s constant, the 100 block averages the paper's own mu-V-T
example forms after discarding equilibration, since the accepted exchanges are the ceiling on how
many such blocks could be formed. `mc-04` asks a different question (the rate against the bench
that chose the sampler) and is not checked here.

**Crystal-water recovery resolves nothing, because the cohort is 1 to 3 waters a target.** The
PLBenchmark source structures hold 3, 2 and 3 deposited waters in total (their own FORMUL records
say `*3(H2 0)`, `*2(H2 0)`, `*3(H2 0)`), of which 3, 1 and 2 lie inside the 8 A sphere. The
stage-1 declaration said "10, 7 and 10 water atoms", which was a count of HETATM lines, three per
water for an oxygen and two hydrogens, plus the FORMUL line. At 1 to 3 units nothing can be
resolved: every per-target recovery claim comes back unverifiable, and tyk2's and thrombin's
cannot even form a bootstrap interval (fewer than 3 units). The numbers, from
`data/water_recovery_<target>.csv` and `data/placement_summary.csv`: at occupancy >= 0.5 the sites
recover 1 of 3 deposited waters in p38, 0 of 1 in tyk2 and 0 of 2 in thrombin, so 1 of 6 over the
three pockets. The count-matched accessible control recovers a given water in 8.7, 13.5 and 11.5
per cent of its 200 draws (W15; p38 agrees at 0.087 [0.075, 0.095] over 3 waters, the other two
have too few waters for an interval), and the polar-contact standard recovers 1 of 6, tyk2's one
water, at no simulation cost. One of six against a control rate near a tenth is not a difference
this design can see. With no occupancy floor every water is recovered (6 of 6), which is the
geometric saturation the evidence notes on W2 and W3 predicted: W3_p38 is refuted at an estimate
of 1.0 for exactly that reason, and the refutation is geometric, not scientific.

**Whether occupancy picks out the sites that sit on a deposited water is UNRESOLVED** (W6,
unverifiable on all three targets; W7, the permuted control, equals or exceeds it on all three).
p38: 1 of 7 labelled sites is in the occupancy shortlist, against the permuted control's 1 of 7;
tyk2 0 of 3 against 0 of 3; thrombin 0 of 4 against the control's 1 of 4. The exact hypergeometric
p is 0.34, 1.0 and 1.0. At 3 to 7 labelled sites this design cannot tell the shortlist from a
permutation of itself in either direction, so nothing is shown here, and in particular nothing is
shown against occupancy as a criterion.

**The known answers hold.** K2 (occupancy against n_obs / n_prod_cycles) agrees at rho = 1.0 on
108, 83 and 131 sites. K3 (the frame and the sphere centre) agrees on all three runs: the worst
site-distance disagreement is 0.0001 A and the centre offset is exactly 0. K1 agrees for p38 and
is unverifiable for tyk2 and thrombin only because 1 and 2 waters cannot carry a bootstrap; the
estimate is 1.0 in all three. The deposited waters used as their own prediction give F1 = 1.0 per
target in `data/placement_summary.csv`.

**What K1 and K3 do and do not establish.** K1 compares two static files, and those two files
share their coordinates exactly (the prepared receptor is the source PDB's ATOM records with the
caps added and the waters removed, which `tests/test_water_tables.py` asserts both ways). It is
therefore a check that the right files were joined, not that the simulation stayed in their frame.
K3 is the check that reaches the simulation, through `placement.frame_ok` on the site table the
run wrote. The direct evidence that the GCMC frame IS the crystal frame is in the data: p38's
sites sit 0.31 and 0.32 A from two of its deposited waters, which cannot happen by accident if a
box translation had moved the system.

### Defects found

1. **`import gcmc_apo` took the wrong copy.** `gcmc_docking_waters/gcmc_apo.py` and
   `gcmc_md_water/code/gcmc_apo.py` are both on the path and are NOT the same file: the docking
   copy has no `--bulk-water-box-A` and no `--solute`. `sys.path.insert(0, ...)` in a loop
   reverses the intended order, so the docking copy won. Nothing would have raised. It was caught
   because the script prints the resolved path and sha256 of every package module it imports
   before it computes anything, and that receipt is in `logs/water_tables.log`.
2. **The deposited-water count in the stage-1 declaration counted PDB lines, not waters** (10, 7,
   10 against the true 3, 2, 3). The claims were designed for "about ten units" and have one to
   three. `context.toml` carries a dated correction; no claimed value was changed.
3. **W12's control column cannot fire, and W13's paired test cannot lose.**
   `recovered_random_occ50` was defined as "recovered in at least half of the 200 draws", and a
   6 to 9 point control recovers a given water in about a tenth of its draws, so the column is 0
   whatever the placement does: W12 agrees by construction and `gcmc_beats_random_occ50` can never
   be -1. This is W3's weakness mirrored and it was mine, registered in amendment 1 and found
   after the first run. Both claims stay as registered with dated notes; the dated replacement is
   W15, the control's mean per-water rate, which is the number quoted above.
4. **The local `gcmc_apo.py` is not the file that ran.** `sha256sum` over ssh: local
   `4d7e392f...`, thira `9e66540b...`, 110 diff lines, the local copy having gained
   `--bulk-water-box-A` since the run. The two functions this analysis uses from it,
   `sdf_heavy_xyz` and `cluster_sites`, are byte-identical between the two copies, which is what
   lets the local one stand in. A run script that lives on the cluster and is edited in the
   checkout afterwards has no single version; the receipt in `logs/water_tables.log` names the
   local one, and this line names the other.

### Decisions returned, not taken

1. **Which occupancy floor is the headline**, 0.5 (the run receipt's own count) or 0.2
   (`placement.NOISE_FLOOR`). Both are in every table.
2. **Whether to quarantine p38 and thrombin from the recovery claims** for production drift
   (-1.50 and +0.648 waters against the package's 0.5 tolerance; W5 unverifiable at 1 of 3 runs).
   Nothing is dropped here: `data/quarantine.csv` carries the flag and the reason at both the 0.5
   and the 2.0 tolerance the two package checks use.
3. **Where the deposited waters should come from.** PLBenchmark's prepared `protein.pdb` is an FEP
   input that kept 2 or 3 waters. The original PDB entries hold hundreds, and a recovery claim
   needs tens per target to resolve anything. Changing the source is a cohort decision.
4. **Whether to re-run with `--frames`.** Without the per-sample record there is no resampling
   unit for a per-site occupancy, so the occupancy figure carries no interval. A re-run with
   `--frames` would cost about the same hour a receptor measured here.
5. **What acceptance rate is acceptable.** W10 says the exchange did not carry the fluctuation; it
   does not say what rate would. NCMC is the sampler option `gcmc_apo.py` already exposes and the
   docstring records a 55 to 366-fold acceptance difference, at a cost nobody here has measured.

## 2026-11-13, amendment 3: the control at a matched point count, and the cohort arithmetic

### Lab-book entry, written before the rule was written and before any number below existed

1. **Question.** Does the GCMC arm recover the deposited waters better than as many random
   accessible points AT THE SAME POINT COUNT, at every occupancy floor and not only at 0.5; and
   how many deposited site waters a per-target recovery claim would need before its exact interval
   could clear anything. Either answer decides whether the recovery question is worth more GPU
   time or needs a different cohort.
2. **Files, rows, independent units.** `data/water_recovery_<target>.csv` (one row per deposited
   water inside the sphere), `data/gcmc_cost.csv` (one row per run, carrying each arm's site
   count), `data/runs/<target>/timing.json`, `data/prepared/<target>/receptor.pdb`. One row of the
   control table is one target and one arm; one row of the sweep is one (cohort size, assumed
   rate) pair. The unit is the water for every measured rate and the target for every mean over
   them. Nothing is averaged across targets.
3. **Method and the choices.** `placement.accessible_points`, the campaign's own control sampler,
   count-matched to each arm, 400 draws at seed 20261114, which is NOT one of the campaign's two
   seeds, so this control is independent of the published one. The intervals are
   `claimcheck.relate.clopper_pearson`, imported rather than reimplemented, so they are the
   intervals `binomial_count` adjudicates with. The assumed-rate grid is declared and no rate is
   chosen: which one to plan on is the owner's decision.
4. **Controls, named.** K4, the exact bound two ways (claimcheck against the closed form
   0.025 ** (1/n), claimed 1.0). K5, the degenerate width at one unit. K6, an arm that places no
   points, whose control rate must be exactly 0. W18, the count-matched accessible control at the
   all-sites count. The standard is the uniform-sphere expectation 1 - (1 - (1.5/r)^3)^n.
5. **Units.** Angstrom for distances; every rate and bound dimensionless on [0, 1] and meaning the
   share of deposited waters recovered; cohort sizes and point counts are counts.
6. **Cost.** CPU seconds, local. No GPU, nothing submitted.

### Results: 49 claims, 14 agree, 3 refuted, 32 unverifiable

`results/claims.json`. 18 of 18 outputs EXECUTED and quotable. `pytest tests -q`: 45 passed.
`check_bestpractices.py --severity must`: the same 9 failures as before this work, none new and
none grown.

**1. The all-sites recovery test is saturated, and now it is a measured claim and not a worry.**
Per target, a cloud of as many random points as the GCMC run produced, drawn in the SAME
water-accessible volume of the SAME sphere, recovers **0.756 of p38's deposited waters (108
points, 400 draws, standard error 0.012), 0.795 of tyk2's (83 points, SE 0.020) and 0.839 of
thrombin's (131 points, SE 0.012)**, against GCMC's 1.000 on all three
(`data/control_rate_all_sites.csv`). W18, the mean over the three targets with the target as the
resampling unit, agrees at 0.797; its interval [0.756, 0.839] is a bootstrap over three values and
is the range of them, which is what three units gives.
 The uniform-sphere expectation
at those counts is 0.51, 0.42 and 0.58; the accessible restriction raises it, because it removes
volume no water could occupy. W2 and W8 count a water as recovered if ANY of 83 to 131 sites is
within 1.5 A of it, so they were never going to fail: an arm that large recovers these waters four
times in five with no placement in it at all.

**2. At the occupancy floor the arm recovers almost nothing, and on two targets it is below the
random control.** Per target, at occupancy >= 0.5: **p38 1 of 3, exact interval [0.008, 0.906],
against a matched random rate of 0.078; tyk2 0 of 1, [0, 0.975], against 0.150; thrombin 0 of 2,
[0, 0.842], against 0.129.** Only p38 is above its control, and its interval covers the control
rate. On tyk2 and thrombin the arm is at zero and the random cloud is not, which is the opposite
of the direction the design predicted. These three numbers are not pooled: a share over six waters
drawn from three different pockets is not a quantity this experiment measures.

**3. The cohort needed, from claimcheck's own interval, and it depends on which bar.** A
per-target recovery claim is adjudicated by whether the whole exact interval lies inside the
registered range [0.5, 1.0]. The smallest cohort that can do that is **6 deposited site waters at
n of n**, then 9 at a true rate of 0.9, 12 at 0.8, 25 at 0.7, 101 at 0.6, and never at 0.5 or
below. Against the measured random rate instead, the answer splits by arm, and the saturated arm
is the expensive one: at the all-sites count (random rate 0.756 to 0.839) a perfect placer needs
14 to 21 waters and nothing below a true rate of 0.9 clears it at any cohort up to 200; **at the
0.5 occupancy floor (random rate 0.078 to 0.150) a perfect placer needs only 2 waters, a true rate
of 0.5 needs 3 to 7, and a true rate of 0.3 needs 12 to 29.** That matters for reading target 2
above: p38's three waters were enough to clear p38's control had the arm recovered all three
(0.292 against 0.078), and it recovered one. At the occupancy floor the cohort is not the only
thing in the way. W16 is refuted: the campaign had **3, 1 and 2 waters, mean 2.0 with a 95%
interval [1.0, 3.0] over 3 runs**, against the 6 the registered range needs.

Six is the two-sided bound and is checked numerically in `tests/test_recovery_cohort.py`
(0.025 ** (1/6) = 0.5407, 0.025 ** (1/5) = 0.4783) and against the bounds claimcheck itself
published here (W8_p38 0.2924 at 3 of 3, W8_thrombin 0.1581 at 2 of 2). K4 does NOT establish it:
a rank correlation is 1.0 against the one-sided bound as well, which is recorded as an
`evidence.note` on K4 and on W16 rather than by editing either claim.
The table is `data/recovery_cohort.csv` and `data/recovery_cohort_minimum.csv`; the scalar
"minimum n" is in `context.pending.toml` and is not a claim, because nothing is resampled in it
and claimcheck has no estimator for the inverse of an interval.

**4. The W3 control was never refuted; its estimator collapsed.** W3_p38 reports 1.000
[1.000, 1.000] over 3 waters and a verdict of refuted, which is a `fraction` bootstrap at 3 of 3
having no width to report. W17_p38, the dated exact replacement reading the same column, gives
**[0.292, 1.000], unverifiable**: three waters cannot tell. W17_tyk2 (0 of 1, [0, 0.975]) and
W17_thrombin (0 of 2, [0, 0.842]) are unverifiable for the same reason. The campaign's one
refuted control is an artifact of the estimator, and the real statement about the control is W18,
which is measured, agrees, and is worse news.

**5. The known answers, and what two of them are worth.** K6 agrees at exactly 0 on all three
targets: an arm that places no points recovers nothing, which is the one that would have caught a
broken control sampler. K4 agrees at rho = 1.000 over 200 cohort sizes, and that is weaker than it
looks: a rank correlation cannot separate the two-sided bound from the one-sided one, and both
claims now carry an `evidence.note` saying so. K5 agrees against [0, 1], a range a width on [0, 1]
cannot fail; it is a guard that an interval came back, nothing more. Both notes were written after
the verdicts and neither claim was edited. The count "14 agree" includes K5.

### A defect in another experiment's declaration, reported and not edited

`gcmc_water_retention`'s C1 states the design requirement as nine site waters and derives it from
"the exact Clopper-Pearson lower bound at n of n is 0.025^(1/n), which is 0.478 at 5 waters and
0.717 at 9". Those two numbers come from different intervals: 0.478 is 0.025 ** (1/5), the
two-sided bound claimcheck uses, and 0.717 is 0.05 ** (1/9), the one-sided one. The two-sided
bound at 9 is 0.664, and the smallest cohort that clears 0.5 is 6, not 9. C1's claimed range is
not edited and its verdict stands: the benchmark holds 4.47 [3.07, 5.93] site waters a target and
is refuted against 9 and would also be refuted against 6. What changes is how far the cohort has
to move, and six is still out of reach for the targets that matter here. **At the real GCMC sphere
centre the deposited entries hold 5, 3 and 5 site waters for p38, tyk2 and thrombin**
(`gcmc_water_retention/data/site_waters_in_sphere_<target>.csv`), so not one of the three run
targets reaches six even when the waters come from the deposited entry rather than from
PLBenchmark's FEP input. The sweep's 6, 3 and 4 for the same three targets are counted from a
DIFFERENT centre, the entry's own ligand centroid, which is the only centre available for the
twelve targets with no prepared receptor; the six targets it puts at or above 6 waters (ptp1b 9,
shp2 9, pde2 8, p38 6, pfkfb3 6, tnks2 6) are at that centre and would have to be recounted at a
real sphere centre before any of them is planned on. Whether to re-register C1 at 6 as a dated
replacement, and at which centre and radius, is the owner's decision.

### Decisions returned, not taken, in addition to the five above

6. **Whether to register dated `binomial_count` replacements for the rest of the collapsed
   `fraction` claims.** W2_p38, W4, K3, K1_p38 and W12_p38 are all at 0 of n or n of n with a
   zero-width bootstrap interval, so "10 agree" overstates what was shown. W8 and W17 are the
   pattern to follow and cost nothing to run.
7. **Which bar the cohort should be sized against,** and it is not one number. The registered
   [0.5, 1.0] range needs 6 waters at a perfect rate. The measured random rate needs 14 to 21 at
   the all-sites count and only 2 to 7 at the 0.5 occupancy floor, because the control is weak
   there. Sizing against the all-sites bar would be sizing against an arm whose test cannot fail.
8. **Whether the recovery question is worth continuing at all.** At the all-sites count the test
   cannot fail; at the occupancy floor the arm recovers 1 of 6 and the cohort cannot resolve it.
   The alternatives are a larger sphere, the deposited entries in place of PLBenchmark's FEP
   input, pooling waters across targets with the target as a stratum, or dropping recovery for the
   retention question `gcmc_water_retention` asks instead.
