# Why the EV-A71 FEP replicates disagree, and what a rerun has to change

*Written 2026-09-04 from the completed runs under `moshe@thira:/home/moshe/cry/project_2`.
Read-only: the network analysis JSON files, the Rowan comparison summaries, the FEP
manifests and the bound-leg runner logs. Nothing was rerun and nothing was written on
thira.*

## The three answers, first

**1. Yes, everything that finished is with GCMC.** All twelve FEP arms seed their bound
leg from a Loch GCMC production frame of the 192-run density series, with bound-leg GCMC
off during the perturbation itself. There is no completed arm without GCMC. The only
no-GCMC item, `runs/_nogcmc_smoke`, is one ligand (x7259a) at `--profile smoke`, and it
failed the equilibration audit and wrote no production output.

**2. The replicates cannot show anything about GCMC, because they do not vary it.** The
three manifests `_fits/fep-runs-rep{1,2,3}_manifest.tsv` are identical apart from the row
index. Every edge starts from the same bound coordinates in all three replicates. Water
placement is held fixed and only the random seed changes, so the observed scatter is FEP
sampling noise at a fixed starting structure, and the design contains zero variation in
the quantity GCMC exists to set.

**3. The scatter is four edges, not a general noise level.** Across the 51 edges present
in all three replicates, the range between replicates is:

| statistic | kcal/mol |
|---|---|
| median edge | 0.33 |
| 90th percentile | 1.69 |
| worst edge | 12.18 |

## Where it comes from

Five edges move by more than 2 kcal/mol between replicates of an identical protocol:

| edge | replicate values / kcal/mol | range |
|---|---|---|
| x7433a to x7501a | -4.79, +7.39, +1.34 | 12.18 |
| x7247a to x7501a | -5.76, -3.23, +1.77 | 7.54 |
| x7161a to x7257a | -6.91, -6.96, -1.71 | 5.25 |
| x7011a to x7127a | +5.43, +8.09, +3.84 | 4.24 |
| x7247a to x7433a | +0.84, +1.49, -0.60 | 2.09 |

**Every one of those magnitudes is unphysical for this series.** The experimental affinities
of all 32 compounds span 3.97 kcal/mol, from pK_D 5.029 to 7.938. An edge predicting a
single-substituent change worth 8.09 kcal/mol is wrong before any statistics are applied.

**Nothing in the current output flags them.** Three checks were tested and two fail:

* **The formal uncertainty does not.** Median per-edge MBAR uncertainty is 0.069 kcal/mol
  against a median replicate range of 0.33 and a worst case of 12.18. The reported error
  understates reproducibility by about a factor of 5 at the median and by more than two
  orders of magnitude on the worst edge. Within one run the estimate is genuinely precise,
  which is why the number looks trustworthy.
* **Lambda overlap does not.** Three of the four worst edges have minimum adjacent overlap
  of 0.07 to 0.12, against a median of 0.145 across the well-behaved edges. Only
  x7161a to x7257a has genuinely dead overlap at 0.0009, and it is the one edge whose
  uncertainty does rise, to 0.28 kcal/mol. Across the whole set, 18 of 153 edge-replicates
  sit below 0.03 minimum overlap.
* **Cycle closure does, and nothing acts on it.** The largest absolute standardised
  residual is 48 in replicate 1, 68 in replicate 2 and 57 in replicate 3. A residual of 68
  means one edge disagrees with the rest of the network by 68 times its own claimed
  uncertainty. This detector is already computed and written into
  `network_analysis/fep_network_analysis.json`, and no acceptance step reads it.

**Two different failures are mixed together.** x7011a to x7259a has a replicate range of
only 1.49 kcal/mol but standardised residuals of -48 and -57. It is reproducibly wrong
rather than noisy, which points at the setup for that pair rather than at sampling.

## The likely mechanism, and how far the evidence goes

Not a charge artefact: all 32 ligands are neutral, so no co-alchemical ion correction is
missing.

The bound-leg logs carry `ghostly._check_rotamer_anchors` warnings of the form "bond 11-12
is a rotatable sp3 bond. Surviving anchor dihedrals may allow rotameric transitions of
ghost atoms". The disappearing group is anchored through a rotatable bond, so it can change
rotamer during a run, and a different replicate can trap a different rotamer. That matches
the chemistry of the failing edges, which are the large create-and-delete perturbations:
benzyl to methyl, methylpyrazolylmethyl to methyl, ethyl to pyrazolylmethyl.

**The evidence supports this as a risk factor, not yet as the cause.** Edges with a
replicate range above 2 kcal/mol carry a median of 24 such warnings against 12 for the
rest, but 49 of 51 edges carry at least one, and several edges with 20 warnings reproduce
to 0.09 kcal/mol. Confirming it means looking at the ghost-group torsion distributions per
replicate on one failing edge.

## Accuracy as it stands, and the comparator

Ligand-level, network-fitted free energies against experiment, mean-centred, 32 ligands:

| arm | Pearson | Spearman | MUE / kcal/mol | RMSE / kcal/mol |
|---|---|---|---|---|
| fep-runs-rep1 | 0.686 | 0.696 | 0.880 | 1.238 |
| fep-runs-rep2 | 0.083 | -0.061 | 1.230 | 1.501 |
| fep-runs-rep3 | 0.178 | 0.042 | 1.028 | 1.194 |
| fep-runs pooled | 0.516 | 0.390 | 0.810 | 0.971 |
| rex2 pooled final | 0.439 | 0.383 | 0.935 | 1.149 |
| rex pooled | 0.164 | -0.092 | 2.048 | 2.922 |

The published reference on the same 32 compounds
(`openbind_ev71_2a_pyrrolidine_benchmark_release/results/rowan_results_overall_by_run.csv`):

| Rowan run | Pearson | Spearman | MAE / kcal/mol | RMSE / kcal/mol |
|---|---|---|---|---|
| xtal_nagl | 0.208 | 0.127 | 0.908 | 1.254 |
| docking_nagl | 0.417 | 0.363 | 0.832 | 1.132 |
| docking_am1bcc | 0.084 | 0.030 | 0.958 | 1.226 |
| docking_am1bcc_4ns | 0.221 | 0.204 | 0.899 | 1.176 |
| docking_am1bcc_350local | 0.381 | 0.331 | 0.830 | 1.084 |
| **docking_am1bcc_0local** | **0.639** | **0.665** | **0.672** | **0.913** |

The pooled GCMC-seeded result beats their crystal-pose arm and does not reach their best
docking-pose arm. The spread between replicates of one protocol, Pearson 0.083 to 0.686,
is larger than the gap between any two methods in either table, so no ranking of methods
is currently supportable.

## What the rerun has to change

Rerunning with new seeds and the same design reproduces the same scatter, because the
starting structures are fixed and the failure is not detected.

**First, reproduce their protocol, because that is also the missing control.** The target
is `docking_am1bcc_0local`: their docked poses, AM1-BCC charges, conventional solvation,
no GCMC. Running that with our engine and landing near RMSE 0.913 kcal/mol and Pearson
0.639 is the reproduction check, and the same run is the no-GCMC baseline every later
GCMC claim needs. One experiment answers both questions, and until it agrees with the
published number, nothing measured on top of it can be attributed to GCMC.

**Second, make the pipeline able to fail.** Three checks, all cheap, all from data already
produced:

1. Reject an edge whose absolute standardised residual exceeds a declared threshold. The
   number is already computed and currently ignored.
2. Reject an edge whose absolute free-energy change exceeds the experimental range of the
   series, here 3.97 kcal/mol. Four edges fail this today.
3. Fit the network weighted by the between-replicate spread rather than the formal MBAR
   uncertainty. As it stands the fit gives the most weight to the edges that are wrong.

**Third, add redundancy.** Fifty-one edges over 32 ligands leaves about 20 independent
cycles, so one bad edge propagates into many ligand estimates. More cycles both dilute a
bad edge and make it detectable through closure.

**Fourth, repair the four edges rather than averaging over them.** Split the large
create-and-delete transformations through an intermediate, or restrain the ghost torsions
the logs already warn about.

**Fifth, if the GCMC claim is the point, vary the water placement.** Replicates must draw
different bound frames from the density series. Today all three share one frame per edge,
so the design holds constant the only thing the study exists to test.
