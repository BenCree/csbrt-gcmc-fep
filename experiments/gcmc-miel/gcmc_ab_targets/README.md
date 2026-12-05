# gcmc_ab_targets

**Step 1 of the water A/B across the bench targets: place the waters and measure what a receptor
costs.** The design in `/home/ben/code/projects/water-network/gcmc-miel/GCMC_AB_TARGETS_DESIGN.md`
has four arms (dry, crystal, GCMC, MD-equilibrated) scored per target against matched decoys, and it
is unpriced. It says so itself: GCMC and MD equilibration "must be measured on one target first, as
docking was, and the number brought back before the full set". This experiment is that measurement.
It commits to no arm, docks nothing and makes no claim about ranking.

Directory: `/home/ben/code/projects/water-network/gcmc-miel/gcmc_ab_targets`.

## What runs

`gcmc_md_water/code/gcmc_apo.py` on thira, by absolute path and never copied: one GCMC
implementation, several experiments. Standard sampler, C-alpha restrained at 100 kJ/mol/nm^2, an
8 A sphere, 200 ghosts, equilibration continued in blocks of 250 cycles until the water number is
flat, then production cycles that give the sites and their occupancies.

**The sphere is centred on the union of the crystal ligands of the series**, written by
`scripts/make_site_sdf.py`. `gcmc_apo.py` reads `--autobox-sdf` by column and takes the first record
only, so a sphere centred on the raw `ligands.sdf` would be centred on whichever ligand PLBenchmark
wrote first. The union is the same site the docking box was built from, so the water placement and
the docking see one pocket. Centroids: p38 828 heavy atoms, thrombin 610, tyk2 301.

## Targets

p38, tyk2 and thrombin. ptp1b and mcl1 are left out on purpose: `charged_bench` measured that the
ITBM library holds 1,249 anions in 34,386 molecules and 63 at -2 or lower, so neither anionic series
can be given charge-matched decoys and neither can be scored in an A/B yet. A water network for a
target that cannot be scored is not worth a GPU-hour.

## Claims, registered before any run

| claim | what it decides |
|---|---|
| `W1_gcmc_costs_at_most_four_gpu_hours_a_receptor` | whether the GCMC arm is cheap beside the 4.05 GPU-hours a short MD ensemble costs per ligand |
| `W4_every_run_settled_KNOWN_ANSWER` | whether the water number went flat before the cap. `gcmc_md_water` left 9 of 15 pockets still filling after 1 ns, so an unsettled run makes W1 a lower bound |
| `W2_<target>_gcmc_recovers_the_crystal_waters_KNOWN_ANSWER` | whether a GCMC site lands within 1.5 A of each deposited water. The prepared receptor carries no waters, so these are held out |
| `W3_<target>_random_sites_do_not_recover_them_CONTROL` | the same count of points drawn uniformly in the same sphere with a declared seed. If random points recover the waters too, W2 is measuring the sphere |

The deposited structures carry 10, 7 and 10 water atoms, so each recovery fraction rests on about
ten units and the intervals will be wide. They are registered per target anyway, because pooling
three receptors would mix three pockets.

**Corrected 2026-11-13.** That count was wrong: 10, 7 and 10 are HETATM LINES, three per water for
an oxygen and two hydrogens, plus the FORMUL line. The structures hold 3, 2 and 3 deposited waters,
of which 3, 1 and 2 lie inside the 8 A sphere, so every per-target recovery claim rests on one to
three units and comes back unverifiable. Amendments 1 and 2 of `context.toml` add 33 claims (41 in
all):
the exact Clopper-Pearson interval in place of a bootstrap that collapses at n of n, an occupancy
floor on the method, a count-matched control drawn in the water-accessible volume and its measured
rate (W15), the polar-contact standard, the occupancy shortlist, and the two run-level diagnostics
W5 and W10. The lab book, the verdicts and the decisions returned to the owner are in `LOG.md`.

## Running it

    snakemake -n all
    snakemake -c4 sites                                  # the site SDFs, CPU, seconds
    snakemake -c1 data/staged.txt                        # copy to thira
    GCMC_SUBMIT=1 snakemake -c1 data/cost_submitted.txt  # ONE target, toy length, timed
    GCMC_SUBMIT=1 snakemake -c1 data/runs_submitted.txt  # all three, production length
    snakemake -c4 all                                    # fetch, tables, figures, verdicts, graph

Do not submit the production run before reading the cost run's `timing.json`. `gcmc_md_water`
measured a 60-fold spread in equilibration time across 15 pockets, so the production length is a
decision taken with the measured rate in hand.

## Status

**2026-11-13 22:15 JST, amendment 3: the control was run at a matched point count and it changes
the reading of the campaign.** 49 claims: 14 agree, 3 refuted, 32 unverifiable. W18 agrees: a
cloud of as many random points as the GCMC run produced, drawn in the same water-accessible volume
of the same sphere, recovers **0.797 of the deposited waters, 95% interval [0.756, 0.839] over 3
targets**, against GCMC's 1.000. The all-sites recovery test cannot fail. At occupancy >= 0.5 the
arm recovers 1 of 6 waters over the three targets against a matched random rate of 0.078 to 0.150.
W16 is refuted: the cohort is 2.0 waters a target [1.0, 3.0] against the 6 claimcheck's exact
interval needs. The figures are `figures/recovery_vs_points.png` and `figures/recovery_cohort.png`
with a commentary each; the full account and the decisions returned are in `LOG.md`.

**2026-11-13 14:30 JST: all three runs are analysed and the verdicts are published.** thira job
107450 finished (thrombin 13:24, tyk2 13:45, p38 14:08, all rc=0). 41 claims adjudicated in
`results/claims.json`: 10 agree, 2 refuted, 29 unverifiable. The GCMC arm costs **0.931 GPU-hours a
receptor, 95% bootstrap interval [0.565, 1.304] over 3 runs** (W1 agrees), which is the number
`PLAN.md` carries as NOT MEASURED. **W10 is refuted on all three runs**: 13 to 21 accepted
insertion and deletion moves of 35,000 against a production water-count total variation of 670 to
844, so the sphere filled by diffusion across its boundary and not by grand canonical exchange.
Crystal-water recovery resolves nothing at 1 to 3 deposited waters a target. Full account, with
the decisions returned to the owner, in `LOG.md`.

2026-11-12 09:24 JST: cost run submitted as thira job 107382 (p38, 50 + 25 cycles, node k0,
RTX 4000 Ada), registered through `jobreg.py` with an acceptance check that reads the occupancies
rather than counting files. Nothing fetched yet.

**Defect found and fixed before the second submission.** The first submission (job 107381) set
`ROOT` to a separate directory so the cost run's outputs could not be mistaken for the campaign's,
and the script derived `PREP=$ROOT/prepared` from it. The task found no inputs, printed "task 0
beyond 0 targets" and **exited 0**. `PREP` is now independent of `ROOT`, and an empty input
directory exits 2 instead of 0: a staging failure is not an array task to skip.
