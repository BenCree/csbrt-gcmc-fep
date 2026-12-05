# Automated workflow for water preparation for MD/RBFE calculations in drug discovery

*Working draft, not ready for submission. The title is the project owner's decision. The referee report REFEREE_2026-12-01.md in this directory records an objection to it: the workflow is described and tested here, but no result shows that its water preparation improves a free-energy calculation. Written in ASD-STE100 Simplified Technical English. Every printed result arrives at build time from a live claims.json file. Every protocol setting and every cost arrives from config/constants.toml with its source (results/tokens.tsv). Author list and journal are decisions of the project owner.*

## Abstract

Buried water can change relative binding free energies. We consolidate a scripted `csbrt` workflow for receptor water modes, GCMC placement, frame selection, `openfe 1.10.0` relative free-energy legs and network fitting. Across the public `water_set` benchmark, the pipeline passes validation on 8 of 8 targets, registered at 0.6 to 1 (agrees). **What the tests show.** On a separate receptor cohort, placed sites beat random points on 11 of 14 receptors, registered at 0.5 to 1 (agrees). They also predict wet MD sites on 8 of 9 receptors. On the EV-A71 2A protease, the pooled standard-series fit beats heavy-atom count on Pearson (0.59) and Spearman (0.601) differences, matching a published docking run within error. Rerunning failing edges recovers 9 of 9 edges, registered at 0.6 to 1 (agrees). Two-seed GCI titration falsifies pooled monotonicity (0.743). Stage-1 OpenFE validation on hsp90_kung (3RLP) stages 13 of 13 edges and accepts 9 of 9 tasks, registered at 0.65 to 1 (agrees). On `water_set`, active-GCMC FEP+ 21-4 lowers per-target RMSE against no-GCMC OpenFE 2024 on 7 of 8 targets, registered at 0.5 to 1 (agrees). **What is not shown.** Placement F1 is low (0.244). No completed protease arm ran without GCMC seeding (0 of 13 arms). Replicates started from one bound frame (51 of 51 edges). Median range is 0.332 kcal/mol, exceeding 2 kcal/mol on 5 of 51 edges against formal error 0.0686 kcal/mol. Paired GCMC differences track replicate spread (0.631), and paired Spearman differences stay within noise. No completed test isolates water preparation in one engine.

## Introduction

Relative free-energy perturbation estimates the difference in binding free energy between two similar ligands (Wang et al. 2015; Mey et al. 2020). Buried water molecules change that difference. When a ligand change displaces or admits water, the calculation must sample the water count as well as the ligand. Plain molecular dynamics exchanges buried water slowly. Grand canonical Monte Carlo (GCMC) inserts and deletes water in a defined region, so it samples the water count directly (Ross et al. 2015).

Water preparation can therefore enter a calculation in two places. A GCMC run can place the water once before the perturbation, which we call seeding. A sampler can also run inside each window of the bound leg, which we call sampling. These are two interventions, and a test of either needs a control without it.

This draft has three parts (Fig. 1). First, we describe the workflow stage by stage and say what it automates and what it leaves to the user. Second, we score its water placement against deposited crystal waters. Third, we report the first full campaign that used it, on the protease, and state what that campaign can and cannot decide.

Best-practice guides ask each edge to report its MBAR uncertainty (Shirts and Chodera 2008), its adjacent lambda overlap and its cycle-closure residual (Mey et al. 2020). These are within-run diagnostics, and a within-run diagnostic cannot show variation that appears only between independent runs. Table 1 states where each standard diagnostic stops and what this work adds.

## Results

### The workflow, stage by stage

The consolidated `csbrt` pipeline (release/csbrt-v1, commit e8f29ce) runs the stages below. Each writes a record that the next stage reads.

**Receptor and ligand preparation.** Receptor preparation normalises proteins under explicit water modes (`unseeded_dry`, `crystal_retained` or `gcmc_seeded`), solvates in a truncated octahedron or dodecahedron and neutralises the box. OpenFE graph parsing verifies ligand coordinates, formal charge conservation and connected topology.

**Water placement.** A GCMC run samples water in a 10 Å sphere around the ligand, with 45 buffer waters and an excess chemical potential of -6.09 kcal/mol. The run repeats for 6 replicas of each of 32 ligands. Hydration sites are clustered and merged into one catalogue.

**Frame selection.** The workflow takes either the medoid replica or distinct seeded replicas for independent starting frames. Its final frame becomes the bound starting structure. Averaging water coordinates is invalid because water molecules are indistinguishable.

**Free-energy legs.** Each edge of a supplied network is mapped and run as bound and free `openfe 1.10.0` `RelativeHybridTopologyProtocol` legs across `unseeded_dry`, `crystal_retained` and `gcmc_seeded` with MBAR, replacing SOMD2 in `csbrt`. Unmasked `gcmc_active` inside NPT `MultiStateSampler` is refused, while historical EV-A71 2A SOMD2 records remain intact. Consolidated preparation enforces leg frame checks and derives deterministic seeds per replicate, leg and window.

**Network fit.** A weighted least-squares solve converts edge free energies into per-ligand values with one anchor ligand.

**What is automated, and what is not.** Every step from prepared inputs to fitted values is scripted and writes digests. Receptor protonation, ligand poses and network topology remain supplied inputs. Earlier replicate pooling had no script, and the earlier engine wrote no random seed.

### Consolidated workflow validation on the water_set benchmark

The consolidated `csbrt` pipeline validates end to end across 8 of 8 targets of the public `water_set` benchmark, registered at 0.6 to 1 (agrees). Under `crystal_retained` mode, receptor preparation preserves the exact deposited crystallographic water count in 8 of 8 targets (exact 95% CI 0.631 to 1, p = 0.00781; agrees), registered at 0.6 to 1. Under `unseeded_dry` mode, it retains 0 molecules (95% CI 0 to 0, 8 targets; agrees), registered at 0 molecules. Deterministic seed derivation is reproducible and collision-free across replicates, legs and windows in 8 of 8 targets (exact 95% CI 0.631 to 1, p = 0.00781; agrees), registered at 0.6 to 1. A seeded uniform draw against edge count is unresolved at 0.217 (95% CI -0.641 to 0.899, 8 targets, p = 0.599, R² = 0.047; unverifiable), registered at 0, reflecting the small target cohort.

### Placed water against deposited crystal waters

The placed water sites match deposited crystal waters better than random points, and the match is weak in absolute terms (Fig. 2). This test uses a separate receptor cohort, not the protease campaign. A predicted point is a site present in at least half of the production samples. A true positive is a one-to-one match to a deposited water within 1.4 Å, a false positive an unmatched point, a false negative an unmatched water. The score is F1, because recall alone rises when water is placed everywhere. The reference waters sit inside a 8 Å sphere of the holo structure, while the placement ran on the apo receptor, so a site in the ligand volume cannot match.

The placement beats the random control on 11 of 14 receptors (95% CI 0.571 to 1, p = 0.0574; agrees), registered at 0.5 to 1, and on 6 of 7 receptors (95% CI 0.571 to 1, p = 0.125; agrees) of the frozen run, registered at 0.5 to 1. Against a polar-contact standard it wins on 4 of 4 receptors (95% CI 1 to 1, p = 0.125; agrees) of the frozen run, registered at 0.5 to 1, while the free run is unresolved at 7 of 9 receptors (95% CI 0.444 to 1, p = 0.18; unverifiable), registered at 0.5 to 1. The mean F1 is 0.244 (95% CI 0.155 to 0.331, 14 receptors; agrees) free, registered at 0 to 0.5, and 0.223 (95% CI 0.129 to 0.313, 7 receptors; agrees) frozen, registered at 0 to 0.5 (Extended Data Fig. 1, Extended Data Fig. 2). The deposited waters as their own predictions return 1 (95% CI 1 to 1, 14 receptors; agrees), registered at 1, and a matched random column is unresolved at 0.535 (95% CI -0.1 to 0.955, 14 receptors, p = 0.056, R² = 0.286; unverifiable), registered at 0.

As a classifier of which sites plain molecular dynamics keeps wet, the placement beats a label permutation on 8 of 9 receptors (95% CI 0.667 to 1, p = 0.0391; agrees), registered at 0.5 to 1, and its precision exceeds the base rate on 8 of 9 receptors (95% CI 0.667 to 1, p = 0.0391; agrees), registered at 0.5 to 1 (Extended Data Fig. 3). The mean Matthews correlation is unresolved at 0.174 (95% CI 0.0793 to 0.28, 15 receptors; unverifiable), registered at 0.1 to 1, and the label known answer returns 1 (95% CI 1 to 1, 9 receptors; agrees), registered at 1. The candidate sites are the only universe here. None of these scores is a binding prediction.

### The campaign seeded from GCMC and sampled without it

Every completed arm of the protease campaign seeds its bound leg from a GCMC water placement and runs the perturbation with the sampler off. The bound-leg records show the sampler off in 12 of 12 arms (exact 95% CI 0.735 to 1, p = 0.000488; agrees), against a registered share of 0.5 to 1. The bound leg seeds from the placement run in 12 of 12 arms (exact 95% CI 0.735 to 1, p = 0.000488; agrees), against a registered share of 0.5 to 1. The arms are three replicates each of several protocols, so they are not independent protocols. One further arm, a test without GCMC, has no completed edge, so no arm completed without GCMC seeding: 0 of 13 arms (exact 95% CI 0 to 0.247, p = 0.000244; agrees), registered at 0 to 0.3. The campaign therefore contains no control for the water stage.

### All replicates of an edge start from one water frame

All replicates of an edge start from the same bound coordinates, so the campaign does not vary the water placement. The per-edge preparation records give one bound-coordinate digest for all replicates in 51 of 51 edges (exact 95% CI 0.93 to 1, p = 8.88e-16; agrees), against a registered share of 0.9 to 1. This claim was registered after the replicate manifests had been compared, so it is not blind. The bound-leg outputs differ between replicates in 51 of 51 edges (exact 95% CI 0.93 to 1, p = 8.88e-16; agrees), registered at 0.9 to 1, and the replicate free energies differ in 51 of 51 edges (exact 95% CI 0.93 to 1, p = 8.88e-16; agrees), registered at 0.9 to 1. A rank correlation registered at 1 on a constant column gives no estimate (unverifiable), as this known answer requires. No record holds a random seed, and the leg script takes no seed argument. Water still moves during each window, so one starting frame does not fix the water during sampling. The scatter below is run-to-run variation from one starting structure, and nobody can reproduce it exactly.

### A few outlier edges dominate the scatter

Most edges reproduce closely, and a few vary by more than half of the experimental affinity span (Fig. 3). The median between-replicate range is 0.332 kcal/mol (95% CI 0.248 to 0.411, 51 edges; agrees), registered at 0.33 kcal/mol. The range exceeds 2 kcal/mol on 5 of 51 edges (exact 95% CI 0.0326 to 0.214, p = 2.33e-09; agrees), registered as a share of 0.098. The hand-written diagnosis that this audit reproduces gives the experimental span of the series as 3.97 kcal/mol. The median formal MBAR standard error is 0.0686 kcal/mol over 153 edge-replicates (Extended Data Fig. 4). Resampling edges instead gives 0.0686 kcal/mol (95% CI 0.0637 to 0.0802, 51 edges; agrees), registered at 0.069 kcal/mol. A range of three runs is not a standard error, so the two medians give no calibration factor. They do show that the formal error is smaller than the run-to-run variation. The smallest adjacent overlap is below 0.03 in 18 of 153 edge-replicates (exact 95% CI 0.0712 to 0.18, p = 2.35e-23; agrees), registered as a share of 0.118. That interval treats each edge-replicate as independent, so its width is a lower bound.

The recomputed tables reproduce the hand-written diagnosis document. Every registered value in this section was transcribed from that document, so these claims test reproduction and not prediction. The document gives potency bounds of pK_D 5.029 to 7.938. All compounds lie inside them, in 32 of 32 ligands (exact 95% CI 0.891 to 1, p = 4.66e-10; agrees), against a registered share of 0.85 to 1. Both bounds are attained, in 2 of 32 ligands (exact 95% CI 0.00766 to 0.208, p = 2.46e-07; agrees), registered as a share of 0.0625. Every outlier-edge value of the document reproduces, in 15 of 15 document values (exact 95% CI 0.782 to 1, p = 0.000061; agrees), against a registered share of 0.75 to 1. A shuffled pairing reproduces none of them, in 0 of 15 document values (exact 95% CI 0 to 0.218, p = 0.000061; agrees), against a registered share of 0 to 0.3. The network table matches the raw analysis in 51 of 51 edges (exact 95% CI 0.93 to 1, p = 8.88e-16; agrees), against a registered share of 0.9 to 1.

### Free-leg failures do not explain the outlier edges

The free-leg minimisation failures of the standard series do not explain its outlier edges (Extended Data Fig. 6). The series built its free legs with the first preparation script, which the pipeline later corrected, and its free-leg logs carry constraint-class minimisation failures. The direct form of the hypothesis does not hold. Of the outlier edges, 0 of 5 edges (exact 95% CI 0 to 0.522, p = 0.0625; refuted) carry such a failure, against a registered share of 0.8 to 1. The weaker form, that failed edges rank high on replicate range, is unresolved at 0.333 (95% CI 0 to 0.68, 51 edges, p = 0.375; unverifiable), registered at 0.5 to 1, because only three edges carry a failure. Whether the spread of an outlier sits in its free leg is also unresolved, 3 of 5 edges (exact 95% CI 0.147 to 0.947, p = 1; unverifiable), registered at 0.8 to 1. No bound leg carries a constraint-class failure, 0 (95% CI 0 to 0, 52 edges; agrees), registered at 0, so the degenerate control on the bound class returns no estimate (unverifiable, registered at 0.5). The range table reproduces the audited scatter, 1 (95% CI 1 to 1, 51 edges, p = 0.0005, R² = 1; agrees), registered at 1 to 1, and a rotated failure column ranks at chance, 0.356 (95% CI 0.0957 to 0.564, 51 edges, p = 0.371; agrees), registered at 0.5. This test is narrow: it reads one class of log line, so it does not exclude a misplacement that left no such line.

In the replica-exchange series the same failures remove the edge instead of widening it. Its failed edges lost their estimate in 6 of 6 edges (exact 95% CI 0.541 to 1, p = 0.0312; agrees), against a registered share of 0.5 to 1; that claim was registered after the data existed.

Two recorded alternatives were tested beside the failure hypothesis (Extended Data Fig. 5). Edges with a smaller adjacent overlap have wider replicate ranges, -0.388 (95% CI -0.593 to -0.132, 51 edges, p = 0.005, R² = 0.15; agrees), registered at -1 to 0. The count of rotatable anchor bonds is unresolved, 0.169 (95% CI -0.129 to 0.448, 51 edges, p = 0.234, R² = 0.0284; unverifiable), registered at 0 to 1. Doubling the number of lambda windows narrows the range on most of a small selection of edges, 6 of 8 edges (95% CI 0.5 to 1, p = 0.289; agrees), registered at 0.5 to 1, while the mean reduction is unresolved, 0.723 kcal/mol (95% CI -0.0784 to 1.55, 8 edges; unverifiable), registered at at least 0 kcal/mol. How those edges were selected is not recorded, so part of any narrowing may be regression to the mean, and the sign-flipped control is unresolved at 0.238 kcal/mol (95% CI -0.807 to 1.02, 8 edges; agrees), registered at 0 kcal/mol.

### Two network remedies fail their nulls

An outlier-edge filter does not separate from random removal of the same number of edges (Extended Data Fig. 7). The filter removes edges by magnitude and closure rules, in an evaluation registered after the data existed. It removes about half of the network edges in each replicate, and the fit is then scored on a subset of the ligands. For rank correlation, the share of random removals that match or beat the filter is 0.208 (95% CI 0.175 to 0.24, 529 draws; refuted), against a registered bound of 0 to 0.05. For error the share is 0.166 (95% CI 0.137 to 0.196, 529 draws; refuted), registered at 0 to 0.05. These intervals resample Monte Carlo draws, not replicates, so they give the precision of the null and not the uncertainty of the experiment. The independent unit is the replicate: rank correlation improves in 2 of 3 replicates (exact 95% CI 0.0943 to 0.992, p = 1; unverifiable), registered at 0.5 to 1, and error improves in 2 of 3 replicates (exact 95% CI 0.0943 to 0.992, p = 1; unverifiable), registered at 0.5 to 1. Random removal itself changes rank correlation by -0.127 (95% CI -0.149 to -0.106, 529 draws; agrees), registered at at most 0.05.

The filter code passes its known answers. A null filter leaves the fit unchanged, with a mean change of 0 (95% CI 0 to 0, 3 replicates; agrees), registered at 0. Every replicate returns the same value, so this check shows only that the null path does nothing. The unfiltered fit reproduces the documented replicate rank correlations to within 0.000186 (95% CI 0.00015 to 0.000252, 3 replicates; agrees), against a registered range of 0 to 0.001.

A fit weighted by between-replicate spread does not separate from the same weights permuted across edges (Extended Data Fig. 8). This experiment is exploratory and was registered after the data existed after the filter result, so its own registration gives it no confirmatory weight. For rank correlation, the share of permutations that match or beat the real weights is 0.562 (95% CI 0.545 to 0.578, 1000 draws; refuted), against a registered bound of 0 to 0.05. For error the share is 0.204 (95% CI 0.192 to 0.216, 1000 draws; refuted), registered at 0 to 0.05. The permuted-weight control registered a mean change of at most 0.05 and reads 0.0615 (95% CI 0.0521 to 0.0708, 1000 draws; refuted), so by its own registration any reweighting raises the rank correlation and the spread comparison is unreadable. Per fold the counts are unresolved: 1 of 3 folds (exact 95% CI 0.0084 to 0.906, p = 1; unverifiable), registered at 0.5 to 1, and 2 of 3 folds (exact 95% CI 0.0943 to 0.992, p = 1; unverifiable), registered at 0.5 to 1.

The spread-weight code passes its known answers. Zero spread weight returns the baseline fit, with a mean change of 0 (95% CI 0 to 0, 3 folds; agrees), registered at 0. The baseline reproduces the documented replicate rank correlations to within 0.000186 (95% CI 0.00015 to 0.000252, 3 folds; agrees), against a registered range of 0 to 0.001.

### Water sampling inside the perturbation does not separate from replicate noise

The paired series does not show an effect of water sampling beyond replicate noise (Fig. 4). Each edge ran three times with the sampler on and three times with it off inside each bound-leg window, at 2.5 ns per window. The registration stated the reading of each claim before the runs, and we follow those readings. The rank correlation of on against off is 0.685 (95% CI 0.496 to 0.818, 51 edges, p = 0.0005, R² = 0.47; refuted), registered at 1. The rows are edge-replicates and the resampling unit is the edge. A registration at perfect rank agreement fails at any noise, so this result shows only that the arms differ. The absolute difference between the arm means tracks the replicate range of the edge, 0.631 (95% CI 0.416 to 0.795, 51 edges, p = 0.0005, R² = 0.398; refuted), registered at 0, which the registration defines as the replicate spread under a new name (Extended Data Fig. 9). A random control gives -0.0786 (95% CI -0.339 to 0.177, 51 edges, p = 0.57, R² = 0.00619; agrees), registered at 0. The hydration test uses the selected edges only and gives 0.771 (95% CI 0 to 1, 6 edges, p = 0.0965, R² = 0.595; agrees), registered at 0, with an interval that covers the whole positive range.

Dated replacements and single-run comparisons were registered on the same data, with ranges chosen after seeing it. They are provisional, and the range is the owner's choice. Read as largely rank-preserving, the sampler against the standard protocol gives 0.845 (95% CI 0.608 to 0.967, 51 edges, p = 0.0005, R² = 0.714; agrees), registered at 0.5 to 1, and the standard against its own replicate gives 0.751 (95% CI 0.509 to 0.927, 51 edges, p = 0.0005, R² = 0.564; agrees), registered at 0.5 to 1, while the on-off pair is unresolved at 0.685 (95% CI 0.496 to 0.818, 51 edges, p = 0.0005, R² = 0.47; unverifiable), registered at 0.5 to 1. One sampler run against one standard run gives 0.711 (95% CI 0.469 to 0.879, 51 edges, p = 0.0005, R² = 0.506; unverifiable), registered at 0.5 to 1, against its own null of one standard run against another, 0.751 (95% CI 0.509 to 0.927, 51 edges, p = 0.0005, R² = 0.564; agrees), registered at 0.5 to 1. At one window length, one run with the sampler against one without gives 0.626 (95% CI 0.355 to 0.829, 51 edges, p = 0.0005, R² = 0.392; unverifiable), registered at 0.5 to 1, against 0.769 (95% CI 0.595 to 0.882, 51 edges, p = 0.0005, R² = 0.591; agrees), registered at 0.5 to 1. The join is sound: one run read by two producers gives 1 (95% CI 1 to 1, 51 edges, p = 0.0005, R² = 1; agrees), registered at 1 to 1, and a rotated standard run finds nothing, 0.218 (95% CI -0.0601 to 0.465, 51 edges, p = 0.128, R² = 0.0474; agrees), registered at 0.

Paired Spearman difference tests evaluate correlation changes directly on the same edges. Swapping a standard-run partner from another standard run to a GCMC run changes rank agreement by -0.0397 (95% CI -0.358 to 0.276, 51 edges, p = 0.833; agrees), registered at 0. At matched window length, swapping a GCMC-off partner to a GCMC-on run gives -0.143 (95% CI -0.357 to 0.0473, 51 edges, p = 0.185; agrees), registered at 0. The self-copy known answer returns 0 (95% CI 0 to 0, 51 edges, p = 1; agrees), registered at 0, and the rotated-partner control returns -0.0076 (95% CI -0.199 to 0.183, 51 edges, p = 0.932; agrees), registered at 0.

The closure claims use 20 cycles, every independent cycle of the network. The same cycles close badly with the sampler on and off, 0.845 (95% CI 0.585 to 0.961, 20 cycles, p = 0.0005, R² = 0.714; refuted), registered at 0, which by its registration means that what spoils closure is not something water sampling touches. The change in closure against the within-arm spread gives 0.471 (95% CI -0.044 to 0.871, 20 cycles, p = 0.045, R² = 0.222; agrees), registered at 0, with an interval about as wide as that of the control, 0.0602 (95% CI -0.432 to 0.535, 20 cycles, p = 0.785, R² = 0.00362; agrees), registered at 0. By the registration of that control a correlation of this size is unresolved, so the closure change is shown to be neither seed noise nor a sampler effect. Cycles whose edges report larger formal errors close worse, 0.537 (95% CI 0.233 to 0.736, 20 cycles, p = 0.0015, R² = 0.288; refuted), registered at 0; that is informative about which cycles are bad and says nothing about the scale of the errors.

In the attempt-rate sweep each arm has one replicate on a few edges, and the sweep includes the reference arm, whose difference from itself is zero by construction at the highest rate. The negative correlations of the difference with attempts, -0.731 (95% CI -0.929 to -0.596, 6 edges, p = 0.0005, R² = 0.535; refuted), registered at 0, and with wall time, -0.528 (95% CI -0.809 to -0.281, 6 edges, p = 0.0085, R² = 0.278; refuted), registered at 0, are therefore partly built in. By its registration this refutation also means that the reference rate of one move every 1 ps is not shown to be converged. The setting sweep against hydration gives 0.801 (95% CI 0.174 to 0.893, 6 edges, p = 0.019, R² = 0.641; refuted), registered at 0, from one replicate per arm.

### Accuracy against experiment

Against experiment, our replica-exchange pooled fit and a published reference run both contain the published reference correlation in their intervals. The cohort is the compound series, and the quantity is the Pearson correlation of predicted against measured binding free energy. Our replica-exchange fit gives 0.439 (95% CI 0.17 to 0.646, 32 ligands, p = 0.004, R² = 0.193; agrees), registered at 0.426, and the published run gives 0.639 (95% CI 0.404 to 0.808, 32 ligands, p = 0.0005, R² = 0.408; agrees), registered at 0.426; both values come from that publication. The two intervals overlap, and no difference test was registered, so this comparison does not rank the two engines. On the same network the two disagree: per edge 0.0292 (95% CI -0.245 to 0.587, 52 edges, p = 0.833, R² = 0.000855; refuted), registered at 0.9, and per ligand -0.0259 (95% CI -0.375 to 0.724, 32 ligands, p = 0.888, R² = 0.000668; refuted), registered at 0.9. Both registrations derived that value from the uncertainties the two engines publish for themselves, so a refutation says that at least one set of uncertainties does not describe its own error.

### Standard-series accuracy against experiment and size baseline

Against experiment on the audited standard EV-A71 2A series (Fig. 6), the pooled fit exceeds heavy-atom count. The paired difference is 0.59 (95% CI 0.113 to 1.01, 32 ligands, p = 0.048; refuted) on Pearson, registered at 0, and 0.601 (95% CI 0.0404 to 1.05, 32 ligands, p = 0.035; refuted) on Spearman, registered at 0. Against published docking on the same ligands, differences remain unresolved. Pearson difference is -0.115 (95% CI -0.388 to 0.122, 32 ligands, p = 0.334; agrees), registered at 0. Spearman difference is -0.129 (95% CI -0.403 to 0.101, 32 ligands, p = 0.268; agrees), registered at 0, and MAE difference is 0.185 (95% CI -0.00336 to 0.377, 32 ligands, p = 0.0715; agrees), registered at 0. Controls and individual correlations sit below.

| check or series | estimate [95% CI] verdict | registered |
|---|---|---|
| self-copy MAE diff | 0 [0, 0, p = 1] agrees | 0 |
| replicate one Spearman check | 0.696 [0.432, 0.86, p = 0.0005] agrees | 0.696 |
| permuted exp control | -0.0513 [-0.414, 0.332, p = 0.793] agrees | 0 |
| size Spearman | -0.0663 [-0.399, 0.309, p = 0.72] agrees | 0 |
| size Pearson | -0.0664 [-0.381, 0.287, p = 0.719] agrees | 0 |
| docking Spearman | 0.665 [0.345, 0.861, p = 0.0005] agrees | 0.665 |
| docking Pearson | 0.639 [0.404, 0.808, p = 0.0005] agrees | 0.639 |
| pooled Pearson | 0.524 [0.259, 0.708, p = 0.0015] unverifiable | 0.4 to 1 |
| pooled Spearman | 0.535 [0.199, 0.774, p = 0.0035] unverifiable | 0.4 to 1 |
| replicate one Pearson | 0.686 [0.483, 0.836, p = 0.0005] agrees | 0.4 to 1 |
| replicate one Spearman | 0.696 [0.432, 0.86, p = 0.0005] agrees | 0.4 to 1 |
| replicate two Pearson | 0.0828 [-0.424, 0.449, p = 0.68] unverifiable | 0.4 to 1 |
| replicate two Spearman | -0.0609 [-0.454, 0.344, p = 0.743] refuted | 0.4 to 1 |
| replicate three Pearson | 0.178 [-0.218, 0.488, p = 0.343] unverifiable | 0.4 to 1 |
| replicate three Spearman | 0.0422 [-0.354, 0.423, p = 0.81] unverifiable | 0.4 to 1 |
| pooled partial given size | 0.538 [0.226, 0.767, p = 0.0025] unverifiable | 0.3 to 1 |
| docking partial given size | 0.664 [0.375, 0.873, p = 0.0005] agrees | 0.3 to 1 |

### Water regimes and cross-engine benchmark across water_set

Across `water_set` (Fig. 7), active-GCMC FEP+ 21-4 lowers per-target ligand RMSE against no-GCMC OpenFE 2024 on 7 of 8 targets (95% CI 0.625 to 1, p = 0.0703; agrees), registered at 0.5 to 1. Edge-error differences over targets remain unresolved across all edges (-0.329 kcal/mol (95% CI -0.842 to 0.075, 8 targets; unverifiable), registered at at most 0 kcal/mol). They are also unresolved on labile and dewet structural edges (-0.452 kcal/mol (95% CI -1.72 to 0.0421, 4 targets; unverifiable), registered at at most 0 kcal/mol). On EV-A71 2A edges, pre-perturbation GCMC hydration scores do not resolve crystallographic water changes (-0.00558 (95% CI -0.301 to 0.256, 52 edges, p = 0.968, R² = 0.000031; unverifiable), registered at 0 to 1).

All benchmark targets pass C-alpha superposition within one Å (8 of 8 targets (exact 95% CI 0.631 to 1, p = 0.00781; agrees), registered at 0.6 to 1). Self-edges displace 0 (95% CI 0 to 0, 8 targets; agrees), registered at 0. Heavy-atom change does not explain OpenFE edge errors (-0.0947 (95% CI -0.428 to 0.138, 8 targets, p = 0.52, R² = 0.00898; agrees), registered at 0). A permuted regime control tracks nothing (-0.0291 (95% CI -0.267 to 0.214, 8 targets, p = 0.771, R² = 0.000845; agrees), registered at 0). Target hsp90_kung (3RLP) shows the widest cross-engine gap and carries 3 labile, 6 dewet structural and 4 intact structural edges.

### Seeded rerun recovery of previously failing edges

Rerunning the failing EV-A71 2A edges under the seeded pipeline recovers every edge. All rerun edges exist in the manifest (9 of 9 edges (exact 95% CI 0.664 to 1, p = 0.00391; agrees), registered at 0.6 to 1). Every failing edge yields three accepted replicates in 9 of 9 edges (exact 95% CI 0.664 to 1, p = 0.00391; agrees), registered at 0.6 to 1. Free-leg minimisation failures never recur in 9 of 9 edges (exact 95% CI 0.664 to 1, p = 0.00391; agrees), registered at 0.6 to 1. Replicates carry distinct seeds and frames in 9 of 9 edges (exact 95% CI 0.664 to 1, p = 0.00391; agrees), registered at 0.6 to 1. Because all edges passed, the acceptance control is undefined (unverifiable, registered at 0).

### Titration pilot on one buried water site

A two-seed Grand Canonical Integration titration on buried water site HS001 of structure x7259a exposes kinetic hydration trapping within single windows (Fig. 5). The titration probes a 4 Å sphere across 36 windows. At strongly unfavourable Adams values, the first seed passes its leak bound (0.024 waters (95% CI 0.014 to 0.0347, 15 blocks; agrees) against at most 0.1 waters), whereas the second seed leaves the leak bound unresolved (0.0613 waters (95% CI 0.022 to 0.113, 15 blocks; unverifiable) against at most 0.1 waters). Near equilibrium -8.04, water fills the site in 5 of 5 blocks (95% CI 1 to 1; agrees) against 0.9 to 1. Single-seed monotonicity bounds remain unresolved, whereas pooling both seeds falsifies adjacent-window monotonicity (0.743 (95% CI 0.6 to 0.886, 35 pairs; refuted) against 0.9 to 1), showing kinetic trapping rather than pure seed noise. Across 36 windows, seed agreement and mean offset stay unresolved against the shuffled control.

| GCI titration check | estimate [95% CI] verdict | registered |
|---|---|---|
| seed one monotonic | 29 of 35 [0.714, 0.943] unverifiable | 0.9 to 1 |
| seed two monotonic | 28 of 35 [0.657, 0.914] unverifiable | 0.9 to 1 |
| two-seed rank agreement | 0.827 [0.65, 0.921, p = 0.0005] unverifiable | 0.9 to 1 |
| mean seed difference | -0.0403 waters [-0.172, 0.106] unverifiable | -0.1 to 0.1 waters |
| shuffled-seed control | -0.0313 [-0.365, 0.319, p = 0.849] agrees | -0.6 to 0.6 |

### Stage-1 OpenFE RelativeHybridTopologyProtocol validation on hsp90_kung

Stage-1 `openfe 1.10.0` `RelativeHybridTopologyProtocol` validation on hsp90_kung (3RLP) stages all edges across `unseeded_dry`, `crystal_retained` and `gcmc_seeded` with zero formal charge change (13 of 13 edges (exact 95% CI 0.753 to 1, p = 0.000244; agrees), registered at 0.7 to 1). Calibrated Loch placement runs (2,000 attempts per cycle, 0.2 ps cadence, 0.5 ns) achieve mean exchange of 470 (95% CI 427 to 509, 8 S0 runs; agrees) against at least 50, with 8 of 8 S0 runs (exact 95% CI 0.631 to 1, p = 0.00781; agrees) exceeding the floor (0.6 to 1). Across the 9 tasks slice (Fig. 8), 9 of 9 tasks (exact 95% CI 0.664 to 1, p = 0.00391; agrees) pass every acceptance check against 0.65 to 1 at 4.44 GPU-h total measured runtime. Minimum adjacent overlap clears 0.03 on 8 of 9 tasks (exact 95% CI 0.518 to 0.997, p = 0.0391; unverifiable) against 0.65 to 1; one `gcmc_seeded` ring-breaking task falls below the floor.

| validation control | estimate [95% CI] verdict | registered |
|---|---|---|
| corrupted twin refusal | 8 of 8 [0.631, 1, p = 0.00781] agrees | 0.6 to 1 |
| clean twin acceptance | 0 of 8 [0, 0.369, p = 0.00781] agrees | 0 to 0.4 |
| staging random control | 0.253 [-0.443, 0.739, p = 0.406] unverifiable | 0 |
| slice random control | -0.0667 [-0.893, 0.744, p = 0.888] unverifiable | 0 |

## Discussion

The workflow places water and runs a campaign end to end. It is not yet shown to improve a free-energy calculation inside one engine.

No completed EV-A71 2A arm ran without GCMC seeding, so no comparison isolates the water stage.

All completed EV-A71 2A replicates of an edge started from one frame, and no seed was recorded for any leg. The placement seed and the Adams value of the paired series are also unrecorded. The completed campaign therefore gives no information about sensitivity to water placement.

The placement scores come from a separate receptor cohort and an apo receptor, and the F1 is low in absolute terms. A placement score is not a binding score.

The standard series carries a free-leg frame defect from preparation script 3195ef9b, corrected in commit 9fc64e8. The paired series used 8c5add16, and neither completed campaign used the final fix 7d23809. The failures do not explain the outlier edges.

Receptor protonation is not recorded, and no pKa prediction was used.

Neither network remedy separates from its null. The paired comparison with the standard protocol compares replicate means with single runs and confounds the sampler with window length and preparation version, while paired Spearman difference tests stay within replicate noise.

The water sampling cost is measured at 2.39x whole-task runtime from accounting records rather than adjudicated as a claim.

### Work needed, and what each piece would decide

The standard-series accuracy evaluation, paired Spearman difference tests, seeded rerun recovery, `csbrt` validation, water-regime atlas and Stage-1 OpenFE slice validation on hsp90_kung (3RLP, 13 of 13 edges, 9 of 9 tasks at 4.44 GPU-h) are complete. Two controlled tests remain to isolate water-stage effects within one engine.

First, the Stage-2 multi-replicate OpenFE campaign on hsp90_kung (3RLP) across `unseeded_dry`, `crystal_retained` and `gcmc_seeded`, carrying 3 labile, 6 dewet structural and 4 intact structural edges (projected 1,047 to 1,170 GPU-h). Because Stage-1 found low adjacent overlap on one `gcmc_seeded` ring-breaking task, Stage-2 launch awaits an owner decision on lambda-window count for the two ring-breaking edges.

Second, an unseeded EV-A71 2A baseline without GCMC. Extending seeded replicates across the full network will also isolate water placement on the protease, at measured per-run SOMD2 costs of 3.62 GPU h (95% CI 3.54 to 3.7, 51 edges; agrees), registered at 2 to 6 GPU h, and 1.68 GPU h (95% CI 1.6 to 1.76, 42 edges; agrees), registered at 1 to 3 GPU h.

The seeded replicate design starts each replicate from its own placement run rather than from one shared frame, and a shim applies a recorded seed. The first chosen frame is the completed campaign's own frame in 25 of 25 ligands (exact 95% CI 0.863 to 1, p = 5.96e-08; agrees), registered at 0.8 to 1, bridging back to it. Each ligand has three distinct placement runs in 25 of 25 ligands (exact 95% CI 0.863 to 1, p = 5.96e-08; agrees), registered at 0.8 to 1, and their final frames differ in which sites hold water in 25 of 25 ligands (exact 95% CI 0.863 to 1, p = 5.96e-08; agrees), registered at 0.5 to 1. The mean number of differing sites per pair is 12.2 sites (95% CI 11.5 to 13, 25 ligands; agrees), registered at at least 1 sites. A frame against itself differs nowhere, 0 sites (95% CI 0 to 0, 25 ligands; agrees), registered at 0 sites, and a random control does not track the difference, -0.245 (95% CI -0.601 to 0.166, 25 ligands, p = 0.234, R² = 0.06; agrees), registered at 0.

The Stage-2 multi-replicate OpenFE campaign on hsp90_kung (3RLP) across `unseeded_dry`, `crystal_retained` and `gcmc_seeded` is staged (1,047 to 1,170 GPU-h) and awaits the owner decision on ring-breaking lambda windows before execution.

A control without GCMC on the full EV-A71 2A network is planned, and it has no result yet.

## Closing

The `csbrt` workflow validates 8 of 8 targets of the public benchmark against 0.6 to 1 (agrees). Rerunning failing protease edges recovers 9 of 9 edges against 0.6 to 1 (agrees). Completed replicates started from one frame in 51 of 51 edges against 0.9 to 1 (agrees), with median range 0.332 kcal/mol against 0.33 kcal/mol (agrees). No completed test isolates the water stage in one engine.

## Methods

**Series, kept apart.** The water placement series samples water around each ligand before any perturbation. The standard series runs three replicates of each edge without replica exchange. The paired series runs each edge with the sampler on and off. A replica-exchange series carries the accuracy comparison. Values are read from each series' own records and are never merged.

**Water placement series.** The sampler runs in a 10 Å sphere with 45 buffer waters, an excess chemical potential of -6.09 kcal/mol and a standard volume read from the same record, with no bulk moves. Dynamics use a 2 fs timestep, particle-mesh Ewald with a 12 Å cutoff and a switching function, and the pressure stage runs at 1 bar. Production writes one frame per cycle, and hydration sites are clustered from those frames.

**Settings shared by the EV-A71 2A SOMD2 series.** Ligands carry AM1-BCC charges and GAFF2 parameters, and the protein uses ff14SB in TIP3P water with 10 Å truncated-octahedron padding. Preparation uses BioSimSpace 2026.1.0 and AmberTools 24.8. Legs run in somd2 2026.1.0 (NPT, 300 K, 1 atm, Langevin middle integrator, barostat every 25 steps, 4 fs timestep, HMR 1.5, PME 7.5 Å cutoff). Each leg uses 11 windows, 100 ps equilibration at 2 fs, and 1 ps energy writes.

**Per SOMD2 series.** The standard series runs 5 ns per window (3195ef9b). The paired series runs 2.5 ns per window (8c5add16), with GCMC active in a 10 Å sphere (45 buffers, -6.09 kcal/mol, standard volume 30.345 cubic Å, move interval 1 ps).

**OpenFE RelativeHybridTopologyProtocol (3RLP).** Consolidated `csbrt` (e8f29ce) runs `openfe 1.10.0` HREX across `unseeded_dry`, `crystal_retained` and `gcmc_seeded` with 1.0 nm complex padding, 1.5 nm solvent padding and 3.0 amu HMR; `gcmc_active` inside NPT `MultiStateSampler` is refused. Stage-1 slice tasks run 0.1 ns equilibration plus 0.25 ns production; Stage-2 uses 1.0 ns plus 5.0 ns. Calibrated Loch GCMC seeding runs 2,000 attempts per cycle every 0.2 ps over 0.5 ns.

**Analysis.** Edge free energies use MBAR (Shirts and Chodera 2008), and ligand values come from weighted least-squares network fits. Water sampling follows grand canonical formalism (Ross et al. 2015). EV-A71 2A SOMD2 legs wrote no seed.

**Claims and statistics.** Claims register in context.toml and adjudicate via claimcheck in Snakemake (Mölder et al. 2021), with post-data claims marked. Intervals use 95% bootstrap over the resampling unit or exact Clopper-Pearson bounds (Clopper and Pearson 1934) with two-sided binomial p against one half. A claim agrees, is refuted or is unverifiable against its registered target, printed in the same paragraph. We read every result in this document at build time from the claims.json files named in atom_claims.tsv: 150 claims from 14 claims files. Protocol constants live in config/constants.toml with each source path. The verdicts use these digests of claimcheck relate.py: 03129ffa0ca72065 (claimcheck commit 7203a90; 3 files), 0675db6ae7ceaf7c (claimcheck commit bf6af30; 3 files), 06a53c4bf7088d50 (claimcheck commit 96b9697; 2 files), 34b19117227b60b0 (claimcheck commit 37339cc; 2 files), b25c2aed2a2ccd2a (claimcheck commit afc00fa; 2 files), a9d417e6b019eb09 (claimcheck commit 7211614; 2 files). Results/digests.tsv lists each checker and context.toml digest. Results/tokens.tsv lists every printed token and its source. Each rebuild re-reads every claims file and stops if any verdict changes.

## Figure legends

**Fig. 1 | Stages of the water-preparation workflow.** Solid boxes show stages with results on disk. Dashed boxes show planned stages. Schematic; no data.

![Fig. 1](results/figs/F1_workflow.png)
<!-- caption sidecar: none -->

**Fig. 2 | Water placement against deposited crystal waters, free run.** One point is one receptor of 14 receptors with deposited waters, from a separate receptor cohort and not from the protease campaign. The axes are the F1 of the placed water sites and of the random control against the deposited waters, matched one to one within 1.4 Å. The placement wins on 11 of 14 receptors, against a registered share of 0.5 to 1 (agrees).

![Fig. 2](/home/ben/code/projects/water-network/experiments/gcmc_placement_f1/figures/claims/P1_gcmc_f1_beats_random_free.png)
<!-- caption sidecar: /home/ben/code/projects/water-network/experiments/gcmc_placement_f1/figures/claims/P1_gcmc_f1_beats_random_free.commentary.md -->

**Fig. 3 | Replicate against replicate in the standard series.** Standard series, one point per edge of 51 edges. The horizontal axis is the relative binding free energy in the first replicate. The vertical axis is the same edge in the second replicate (blue circles) or the third replicate (red squares). The grey line is y = x. No error bars are drawn. The median between-replicate range is 0.332 kcal/mol, registered at 0.33 kcal/mol (agrees). The range exceeds 2 kcal/mol on 5 of 51 edges.

![Fig. 3](/home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter/figures/replicate_scatter.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter/figures/replicate_scatter.commentary.md -->

**Fig. 4 | Water sampling on against off in the paired series.** Paired series, 51 edges. One point is one edge-replicate: the relative binding free energy with water sampling on (horizontal) against off (vertical). The line is y = x. No error bars are drawn. The rank correlation is 0.685, registered at 1 (refuted); a registration at perfect agreement fails at any noise, so this shows only that the arms differ.

![Fig. 4](/home/ben/code/projects/water-network/gcmc-miel/gcmc_ab/figures/claims/G1_gcmc_does_not_reorder.png)
<!-- caption sidecar: /home/ben/code/projects/water-network/gcmc-miel/gcmc_ab/figures/claims/G1_gcmc_does_not_reorder.commentary.md -->

**Fig. 5 | Grand Canonical Integration titration of buried water site HS001.** One replica of the protease structure x7259a. One point is the mean water count in a 4 Å sphere around site HS001 for one Adams window. Error bars are the standard deviation across the blocks of that window. The red dashed line marks the Adams value -8.04. The grey dotted line marks the 0.1 waters leak bound. Low-B mean occupancy is 0.024 waters against a registered bound of at most 0.1 waters (agrees).

![Fig. 5](/home/ben/code/projects/free-energy/experiments/ev71_gci_titration_pilot/figures/gci_titration.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/ev71_gci_titration_pilot/figures/gci_titration.commentary.md -->

**Fig. 6 | Standard-series pooled fit and published reference against experiment.** One point is one ligand of 32 ligands. Horizontal: measured binding free energy. Vertical: mean-centred predicted binding free energy from the pooled standard-series fit (filled circles) or the published docking reference run (grey triangles). The solid line is y = x. No error bars are drawn. Against experiment, the paired Pearson difference between our pooled fit and the published run is -0.115, registered at 0 (agrees).

![Fig. 6](/home/ben/code/projects/free-energy/experiments/ev71_standard_accuracy/figures/standard_vs_exp.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/ev71_standard_accuracy/figures/standard_vs_exp.commentary.md -->

**Fig. 7 | No-GCMC OpenFE versus active-GCMC FEP+ edge errors by water regime.** One point is one edge across 8 targets of the public water_set benchmark. Horizontal: OpenFE 2024 (no-GCMC) absolute edge error. Vertical: FEP+ 21-4 (active-GCMC) cycle-closed absolute edge error. Markers show crystallographic water regime: vermilion circles for labile, orange squares for dewet structural and blue triangles for intact structural edges. The dashed line is y = x. Active-GCMC FEP+ lowers per-target ligand RMSE on 7 of 8 targets, against a registered share of 0.5 to 1 (agrees).

![Fig. 7](/home/ben/code/projects/free-energy/experiments/water_regime_atlas/figures/openfe_vs_fepplus_by_regime.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/water_regime_atlas/figures/openfe_vs_fepplus_by_regime.commentary.md -->

**Fig. 8 | Minimum adjacent MBAR state overlap across Stage-1 OpenFE slice tasks.** Target hsp90_kung (3RLP), 9 tasks across three perturbation edges and three hydration modes. One bar is the minimum first off-diagonal MBAR state overlap across bound and free legs; no error bars are drawn. Grey marks unseeded_dry, blue marks crystal_retained and red marks gcmc_seeded. The dashed horizontal line marks the 0.03 overlap floor. Tasks exceed that floor on 8 of 9 tasks against a registered share of 0.65 to 1 (unverifiable).

![Fig. 8](/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_openfe/figures/openfe_slice_overlaps.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/hsp90_3rlp_openfe/figures/openfe_slice_overlaps.commentary.md -->

## Tables

**Table 1 | Where standard practice stops and what this work adds.** Each row names a question, where standard practice stops, and the result here with its series.

| question | standard practice stops at | this work adds |
|---|---|---|
| does the placed water sit where water is seen? | recall of deposited waters | placement beats random on 11 of 14 receptors, mean F1 0.244 |
| does the placement predict what dynamics keeps wet? | occupancy correlation | beats a label permutation on 8 of 9 receptors |
| does the design vary the water placement? | assumes replicates sample the start | one bound-coordinate digest per edge in 51 of 51 edges |
| how large is the replicate scatter? | the formal error, median 0.0686 kcal/mol | median range 0.332 kcal/mol, above 2 kcal/mol on 5 of 51 edges |
| do failed free legs explain the outliers? | not examined | outliers with a failure: 0 of 5 edges |
| does water sampling change edge values? | sampling without a replicate null | on-off difference against replicate range, 0.631 |
| how accurate is the fit against experiment? | one published correlation | our fit 0.439, published run 0.639 |

**Table 2 | Edges with missing or failed runs, and seeded rerun recovery.** One row per series, never merged. Replica exchange is registered after the data existed. Seeded reruns recover 9 of 9 edges (0.6 to 1), with 9 of 9 edges free-leg failures (0.6 to 1) and 9 of 9 edges distinct seeds and frames (0.6 to 1).

| series | edge or edges | record |
|---|---|---|
| standard | x7317a_to_x7427a | no analysis record; absent from paired manifest |
| standard | x7026a_to_x7510a | constraint-class free-leg failure in one replicate; estimate present |
| standard | x7135a_to_x7570a, x7257a_to_x7475a | constraint-class free-leg failure in all replicates; estimate present |
| standard | all edges of replicate one | unsupported-kernel error on first launch; recovered on relaunch |
| replica exchange | x6832a_to_x7135a, x6832a_to_x7175a, x6832a_to_x7259a, x6832a_to_x7309a, x6832a_to_x7570a, x7135a_to_x7570a | free-leg failure in all replicates, no estimate: 6 of 6 edges |
| paired | x7317a_to_x7427a | absent from manifest |
| paired | x7433a_to_x7501a, x7475a_to_x7510a, x7491a_to_x7501a | unreachable in earlier basis (ERRORS #307); current basis spans 20 cycles |
| seeded rerun | x6832a_to_x7135a, x6832a_to_x7175a, x6832a_to_x7259a, x6832a_to_x7309a, x6832a_to_x7570a, x7026a_to_x7510a, x7135a_to_x7570a, x7257a_to_x7475a, x7317a_to_x7427a | recovered: 9 of 9 edges accepted with distinct seeds and frames |

## Extended Data legends

**Extended Data Fig. 1 | Water placement F1 in absolute terms, free run.** F1 of the placed water sites per receptor, 14 receptors. The mean is 0.244 against a registered range of 0 to 0.5 (agrees), so the placement is a weak classifier of deposited waters in absolute terms.

![Extended Data Fig. 1](/home/ben/code/projects/water-network/experiments/gcmc_placement_f1/figures/claims/P3_gcmc_f1_is_below_half_free.png)
<!-- caption sidecar: /home/ben/code/projects/water-network/experiments/gcmc_placement_f1/figures/claims/P3_gcmc_f1_is_below_half_free.commentary.md -->

**Extended Data Fig. 2 | Water placement against deposited crystal waters, frozen run.** Frozen-protein run, 4 receptors. The placement beats the polar-contact standard on 4 of 4 receptors, against a registered share of 0.5 to 1 (agrees). The cohort is small, so the same comparison on the free run is unresolved.

![Extended Data Fig. 2](/home/ben/code/projects/water-network/experiments/gcmc_placement_f1/figures/claims/P2_gcmc_f1_beats_standard_frozen.png)
<!-- caption sidecar: /home/ben/code/projects/water-network/experiments/gcmc_placement_f1/figures/claims/P2_gcmc_f1_beats_standard_frozen.commentary.md -->

**Extended Data Fig. 3 | Placed sites against the sites plain molecular dynamics keeps wet.** One point is one receptor of 9 receptors. The placement beats the label permutation on 8 of 9 receptors, against a registered share of 0.5 to 1 (agrees). The universe of sites is the candidate sites only, so a water that was never a candidate cannot be recalled.

![Extended Data Fig. 3](/home/ben/code/projects/water-network/experiments/gcmc_md_classification/figures/claims/P1_gcmc_f1_beats_the_permutation_null.png)
<!-- caption sidecar: /home/ben/code/projects/water-network/experiments/gcmc_md_classification/figures/claims/P1_gcmc_f1_beats_the_permutation_null.commentary.md -->

**Extended Data Fig. 4 | Formal MBAR standard errors across edge-replicates of the standard series.** Formal MBAR standard error of each of 153 edge-replicates. The median is 0.0686 kcal/mol, registered at 0.069 kcal/mol (agrees). The edge-replicates of one edge are not independent; the interval clustered on the edge is in the text.

![Extended Data Fig. 4](/home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter/figures/claims/D1_median_mbar_uncertainty_is_0p069.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter/figures/claims/D1_median_mbar_uncertainty_is_0p069.commentary.md -->

**Extended Data Fig. 5 | Lambda overlap against replicate range in the standard series.** One point is one edge of 51 edges. Horizontal: the smallest adjacent-window overlap of the edge. Vertical: the between-replicate range. The rank correlation is -0.388 against a registered range of -1 to 0 (agrees).

![Extended Data Fig. 5](/home/ben/code/projects/free-energy/experiments/ev71_outlier_edge_diagnostic/figures/claims/O6_lower_lambda_overlap_wider_replicate_range.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/ev71_outlier_edge_diagnostic/figures/claims/O6_lower_lambda_overlap_wider_replicate_range.commentary.md -->

**Extended Data Fig. 6 | Outlier edges against free-leg minimisation failures.** The outlier edges of the standard series, 5 edges. The count that carry a constraint-class free-leg failure is 0 of 5 edges, against a registered share of 0.8 to 1 (refuted). At this cohort size the count can refute and can never agree.

![Extended Data Fig. 6](/home/ben/code/projects/free-energy/experiments/ev71_outlier_edge_diagnostic/figures/claims/O2_outlier_edges_are_failed_free_leg_edges.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/ev71_outlier_edge_diagnostic/figures/claims/O2_outlier_edges_are_failed_free_leg_edges.commentary.md -->

**Extended Data Fig. 7 | Outlier-edge filter against random edge removal on rank correlation.** The share of random same-size removals that match or beat the filter, an empirical one-sided p registered after the data existed. It is 0.208 against a registered bound of 0 to 0.05 (refuted). The interval resamples Monte Carlo draws, not replicates.

![Extended Data Fig. 7](/home/ben/code/projects/free-energy/experiments/fep_edge_filter_retrospective/figures/claims/M1_filter_beats_random_removal_on_spearman_POSTHOC.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/fep_edge_filter_retrospective/figures/claims/M1_filter_beats_random_removal_on_spearman_POSTHOC.commentary.md -->

**Extended Data Fig. 8 | Spread-weighted network fit against permuted weights on rank correlation.** Exploratory experiment, chosen after the filter result, registered after the data existed. The share of permutations that match or beat the real spread weights is 0.562 against a registered bound of 0 to 0.05 (refuted).

![Extended Data Fig. 8](/home/ben/code/projects/free-energy/experiments/fep_spread_weighted_fit_exploratory/figures/claims/M1_spread_weights_beat_permuted_weights_on_spearman_EXPLORATORY.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/fep_spread_weighted_fit_exploratory/figures/claims/M1_spread_weights_beat_permuted_weights_on_spearman_EXPLORATORY.commentary.md -->

**Extended Data Fig. 9 | On-off difference against replicate range in the paired series.** Paired series, one point per edge of 51 edges. Horizontal: the absolute difference between the arm means. Vertical: the largest within-arm replicate range of the same edge. The line is y = x; most edges lie above it, where the on-off difference is smaller than the replicate range. The rank correlation is 0.631, registered at 0 (refuted).

![Extended Data Fig. 9](/home/ben/code/projects/water-network/gcmc-miel/gcmc_ab/figures/claims/G3_effect_is_just_noise.png)
<!-- caption sidecar: /home/ben/code/projects/water-network/gcmc-miel/gcmc_ab/figures/claims/G3_effect_is_just_noise.commentary.md -->

## Supplementary text

The file results/atoms.tsv of the gcmc_fep_paper_atoms experiment lists every atom with its upstream claim identifiers and digests. The file REFEREE_2026-12-01.md in this directory lists each defect found in the earlier drafts, the work each one needs, and the objection to the present title.

## Data and code availability

No public deposit exists yet, and the choice of repository is a decision of the project owner. The file results/tokens.tsv of this experiment names the source claims file of every printed number. The staged run records of each series are in the data directories of the experiments named in the Methods.

## References

- Clopper, Pearson (1934). The use of confidence or fiducial limits illustrated in the case of the binomial. Biometrika. doi:10.1093/biomet/26.4.404
- Mey, Allen, Bruce Macdonald et al. (2020). Best practices for alchemical free energy calculations. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.2.1.18378
- Mölder, Jablonski, Letcher et al. (2021). Sustainable data analysis with Snakemake. F1000Research. doi:10.12688/f1000research.29032.2
- Ross, Bodnarchuk, Essex (2015). Enhancing water sampling in free energy calculations with grand canonical Monte Carlo. Journal of the American Chemical Society. doi:10.1021/jacs.5b07940
- Shirts, Chodera (2008). Statistically optimal analysis of samples from multiple equilibrium states. Journal of Chemical Physics. doi:10.1063/1.2978177
- Wang, Wu, Deng et al. (2015). Accurate and reliable prediction of relative ligand binding potency in prospective drug discovery by way of a modern free-energy calculation protocol and force field. Journal of the American Chemical Society. doi:10.1021/ja512751q
