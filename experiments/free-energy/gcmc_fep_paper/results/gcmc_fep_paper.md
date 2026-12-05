# Automated workflow for water preparation for MD/RBFE calculations in drug discovery

*Working draft, not ready for submission. The title is the project owner's decision. The referee report REFEREE_2026-12-01.md in this directory records an objection to it: the workflow is described and tested here, but no result shows that its water preparation improves a free-energy calculation. Written in ASD-STE100 Simplified Technical English. Every printed result arrives at build time from a live claims.json file. Every protocol setting and every cost arrives from config/constants.toml with its source (results/tokens.tsv). Author list and journal are decisions of the project owner.*

## Abstract

Buried water can shift relative binding free energies. We consolidate a scripted `csbrt` workflow for receptor water modes, GCMC placement, frame selection, `openfe 1.10.0` relative free-energy legs and network fitting. Across `water_set`, the pipeline passes validation on 8 of 8 targets, registered at 0.6 to 1 (agrees).

Placed sites beat random points on 11 of 14 receptors, registered at 0.5 to 1 (agrees). They also predict wet MD sites on 8 of 9 receptors. On EV-A71 2A, the pooled standard-series fit beats heavy-atom count on Pearson (0.59) and Spearman (0.601) differences. Rerunning failing edges recovers 9 of 9 edges, registered at 0.6 to 1 (agrees). Stage-1 OpenFE on hsp90_kung (3RLP) stages 13 of 13 edges and accepts 9 of 9 tasks, registered at 0.65 to 1 (agrees). On `water_set`, active-GCMC FEP+ 21-4 lowers ligand RMSE against OpenFE 2024 on 7 of 8 targets, registered at 0.5 to 1 (agrees). Two-seed GCI titration falsifies monotonicity (0.743). Adams replica exchange restores 35 of 35 pairs against 0.9 to 1 (agrees). Bulk calibration shows permeable-boundary leaks (8 of 8 seeds). Multi-replica EV-A71 2A runs reproduce site ranks (0.727) against 0.65 to 1 (agrees).

Placement F1 stays low (0.244). No protease arm ran without GCMC seeding (0 of 13 arms). Replicates started from one bound frame (51 of 51 edges), with median range 0.332 kcal/mol against 0.0686 kcal/mol formal error. Paired GCMC differences track replicate spread (0.631). No completed test isolates water preparation in one engine.

## Introduction

Relative free-energy perturbation estimates binding free-energy differences between similar ligands (Wang et al. 2015; Mey et al. 2020; Baumann et al. 2026). Buried water networks can alter affinity when ligand changes displace or admit pocket waters (Darby et al. 2019; Bruce Macdonald et al. 2018; Wahl and Smie\vsko 2019). Plain molecular dynamics exchanges occluded waters slowly. Grand canonical Monte Carlo (GCMC) inserts and deletes water directly at a target chemical potential (Adams 1974; Adams 1975; Woo et al. 2004; Deng and Roux 2008; Ross et al. 2015; Samways et al. 2020).

Water preparation enters a calculation in two places. GCMC can seed starting frames before alchemical sampling, or run inside bound-leg windows (Ross et al. 2020; Hui and de Groot 2026). Testing either intervention requires an unseeded control within the same engine (Hahn et al. 2022; Ge et al. 2022).

This draft has three parts (Fig. 1). First, we document the `csbrt` workflow, GCMC site consistency, and GCI calibration (Ross et al. 2017; Hatch et al. 2025). Second, we score water placement against crystal waters and plain MD (Samways et al. 2020). Third, we audit the EV-A71 2A campaign, cross-engine `water_set` comparisons, and Stage-1 `openfe 1.10.0` validation (Ross et al. 2023; Amaro et al. 2025).

Best-practice guides recommend reporting MBAR uncertainty (Shirts and Chodera 2008), adjacent lambda overlap, and cycle-closure residuals (Mey et al. 2020; Hahn et al. 2022). Those are within-run diagnostics that miss variation between independent runs. Table 1 states where standard diagnostics stop and what this work adds.

## Results

### The workflow, stage by stage

The consolidated `csbrt` pipeline (release/csbrt-v1, commit e8f29ce) runs the stages below. Each writes a record that the next stage reads.

**Receptor and ligand preparation.** Preparation normalises proteins under `unseeded_dry`, `crystal_retained` or `gcmc_seeded` modes, solvates in an octahedron or dodecahedron, and neutralises the box. OpenFE parsing verifies ligand coordinates, formal charge conservation, and connected topology.

**Water placement.** GCMC samples water in a 10 Å ligand sphere with 45 buffers at -6.09 kcal/mol. Runs repeat for 6 replicas of 32 ligands before clustering hydration sites.

**Frame selection.** The workflow selects the medoid replica or distinct seeded replicas for independent starting frames. Its final frame becomes the bound starting structure. Averaging water coordinates is invalid because water molecules are indistinguishable.

**Free-energy legs.** Each edge runs bound and free openfe 1.10.0 `RelativeHybridTopologyProtocol` legs with MBAR, replacing SOMD2 in `csbrt`. Legs span `unseeded_dry`, `crystal_retained` and `gcmc_seeded` modes. Unmasked `gcmc_active` inside NPT `MultiStateSampler` is refused, while historical EV-A71 2A SOMD2 records remain intact. Preparation enforces leg frame checks and deterministic seeds per replicate, leg and window.

**Network fit.** A weighted least-squares solve converts edge free energies into per-ligand values with one anchor ligand.

**What is automated, and what is not.** Every step from prepared inputs to fitted values is scripted and writes digests. Receptor protonation (Olsson et al. 2011), ligand poses (Bieniek et al. 2022), and network topology remain supplied inputs. Earlier replicate pooling had no script, and the earlier engine wrote no random seed.

### Consolidated workflow validation on the water_set benchmark

The consolidated `csbrt` pipeline validates end to end across 8 of 8 targets of the public `water_set` benchmark, registered at 0.6 to 1 (agrees). Under `crystal_retained` mode, preparation preserves the exact crystallographic water count in 8 of 8 targets (exact 95% CI 0.631 to 1, p = 0.00781; agrees), registered at 0.6 to 1. Under `unseeded_dry` mode, it retains 0 molecules (95% CI 0 to 0, 8 targets; agrees), registered at 0 molecules. Deterministic seed derivation is reproducible and collision-free across replicates, legs and windows in 8 of 8 targets (exact 95% CI 0.631 to 1, p = 0.00781; agrees), registered at 0.6 to 1. A seeded uniform draw against edge count is unresolved at 0.217 (95% CI -0.641 to 0.899, 8 targets, p = 0.599, R² = 0.047; unverifiable), registered at 0, reflecting the small target cohort.

### Placed water against deposited crystal waters

Placed water sites match crystal waters better than random points, though absolute F1 stays low (Fig. 2). This cohort excludes the protease. Predicted points appear in half of samples. A true positive matches within 1.4 Å. Unmatched predictions are false positives; unmatched waters are false negatives. We score F1 because recall alone rises everywhere. Reference waters sit within 8 Å of holo structures, whereas placement ran on apo receptors, excluding ligand-volume sites.

Free-run placement beats random on 11 of 14 receptors (95% CI 0.571 to 1, p = 0.0574; agrees) against 0.5 to 1. Frozen placement wins on 6 of 7 receptors (95% CI 0.571 to 1, p = 0.125; agrees) against 0.5 to 1. Against polar contacts, frozen placement wins on 4 of 4 receptors (95% CI 1 to 1, p = 0.125; agrees) against 0.5 to 1. The free run is unresolved at 0.778 (95% CI 0.444 to 1, 9 receptors, p = 0.18; unverifiable) against 0.5 to 1. Mean F1 is 0.244 (95% CI 0.155 to 0.331, 14 receptors; agrees) free against 0 to 0.5, and 0.223 (95% CI 0.129 to 0.313, 7 receptors; agrees) frozen against 0 to 0.5 (Extended Data Fig. 1, Extended Data Fig. 2). Crystal self-prediction returns 1 (95% CI 1 to 1, 14 receptors; agrees) against 1. Random ranking is unresolved at 0.535 (95% CI -0.1 to 0.955, 14 receptors, p = 0.056, R² = 0.286; unverifiable) against 0.

Against wet MD sites, placement beats label permutation on 8 of 9 receptors (95% CI 0.667 to 1, p = 0.0391; agrees) against 0.5 to 1 (Extended Data Fig. 3). Precision exceeds the base rate on 8 of 9 receptors (95% CI 0.667 to 1, p = 0.0391; agrees) against 0.5 to 1. Mean Matthews correlation is unresolved at 0.174 (95% CI 0.0793 to 0.28, 15 receptors; unverifiable) against 0.1 to 1. Label self-prediction returns 1 (95% CI 1 to 1, 9 receptors; agrees) against 1. Only candidate sites enter here; none tests binding affinity.

### The campaign seeded from GCMC and sampled without it

Every completed arm of the protease campaign seeds its bound leg from GCMC placement and runs perturbation sampling with GCMC off. Bound-leg records show GCMC off in 12 of 12 arms (exact 95% CI 0.735 to 1, p = 0.000488; agrees), against a registered share of 0.5 to 1. Bound legs seed from placement runs in 12 of 12 arms (exact 95% CI 0.735 to 1, p = 0.000488; agrees), against a registered share of 0.5 to 1. The arms are three replicates each of several protocols, so they are not independent protocols. No arm completed without GCMC seeding: 0 of 13 arms (exact 95% CI 0 to 0.247, p = 0.000244; agrees), registered at 0 to 0.3. The campaign therefore contains no control for the water stage.

### All replicates of an edge start from one water frame

All replicates of an edge start from the same bound coordinates, so the campaign does not vary water placement. Per-edge preparation records give one bound-coordinate digest across replicates in 51 of 51 edges (exact 95% CI 0.93 to 1, p = 8.88e-16; agrees), against 0.9 to 1. This claim was registered after replicate manifests had been compared, so it is not blind. Bound-leg outputs differ across replicates in 51 of 51 edges (exact 95% CI 0.93 to 1, p = 8.88e-16; agrees), registered at 0.9 to 1. Replicate free energies differ in 51 of 51 edges (exact 95% CI 0.93 to 1, p = 8.88e-16; agrees), registered at 0.9 to 1. A rank correlation registered at 1 on a constant column gives no estimate (unverifiable), as required. No record holds a random seed, and the leg script takes no seed argument. Water still moves during sampling, so one starting frame does not fix water positions. The scatter below is run-to-run variation from one structure and cannot be reproduced exactly.

### A few outlier edges dominate the scatter

Most edges reproduce closely, whereas a few vary by more than half the experimental affinity span (Fig. 3). Median between-replicate range is 0.332 kcal/mol (95% CI 0.248 to 0.411, 51 edges; agrees), registered at 0.33 kcal/mol. The range exceeds 2 kcal/mol on 5 of 51 edges (exact 95% CI 0.0326 to 0.214, p = 2.33e-09; agrees), registered at 0.098. The hand-written diagnosis gives the experimental span as 3.97 kcal/mol. Median formal MBAR standard error is 0.0686 kcal/mol over 153 edge-replicates (Extended Data Fig. 4). Resampling edges instead gives 0.0686 kcal/mol (95% CI 0.0637 to 0.0802, 51 edges; agrees), registered at 0.069 kcal/mol. A three-run range is not a standard error, so these medians yield no calibration factor. Formal error is nonetheless smaller than run-to-run variation. Smallest adjacent overlap falls below 0.03 in 18 of 153 edge-replicates (exact 95% CI 0.0712 to 0.18, p = 2.35e-23; agrees), registered at 0.118. That interval treats edge-replicates as independent, so its width is a lower bound.

Recomputed tables reproduce the hand-written diagnosis document. Every registered value in this section was transcribed from that document, testing reproduction rather than prediction. The document gives potency bounds of pK_D 5.029 to 7.938. All compounds lie inside them in 32 of 32 ligands (exact 95% CI 0.891 to 1, p = 4.66e-10; agrees), against 0.85 to 1. Both bounds are attained in 2 of 32 ligands (exact 95% CI 0.00766 to 0.208, p = 2.46e-07; agrees), registered at 0.0625. Every documented outlier-edge value reproduces in 15 of 15 document values (exact 95% CI 0.782 to 1, p = 0.000061; agrees), against 0.75 to 1. A shuffled pairing reproduces none of them in 0 of 15 document values (exact 95% CI 0 to 0.218, p = 0.000061; agrees), against 0 to 0.3. The network table matches raw analysis in 51 of 51 edges (exact 95% CI 0.93 to 1, p = 8.88e-16; agrees), against 0.9 to 1.

### Free-leg failures do not explain the outlier edges

Free-leg minimisation failures of the standard series do not explain its outlier edges (Extended Data Fig. 6). That series built free legs with the initial preparation script, and its free-leg logs record constraint-class minimisation failures. The direct hypothesis fails. Among outlier edges, 0 of 5 edges (exact 95% CI 0 to 0.522, p = 0.0625; refuted) carry such a failure, against 0.8 to 1. Failed edges ranking high on range is unresolved at 0.333 (95% CI 0 to 0.68, 51 edges, p = 0.375; unverifiable), registered at 0.5 to 1. Only three edges carry such a failure. Whether outlier spread sits in the free leg is also unresolved, 3 of 5 edges (exact 95% CI 0.147 to 0.947, p = 1; unverifiable), registered at 0.8 to 1. No bound leg carries a constraint-class failure, 0 (95% CI 0 to 0, 52 edges; agrees), registered at 0. The degenerate bound-class control returns no estimate (unverifiable, registered at 0.5). The range table reproduces the audited scatter, 1 (95% CI 1 to 1, 51 edges, p = 0.0005, R² = 1; agrees), registered at 1 to 1. A rotated failure column ranks at chance, 0.356 (95% CI 0.0957 to 0.564, 51 edges, p = 0.371; agrees), registered at 0.5. This test reads one log class only and cannot rule out unlogged misplacement.

In the replica-exchange series, the same failures remove edges rather than widening them. Failed edges lost their estimate in 6 of 6 edges (exact 95% CI 0.541 to 1, p = 0.0312; agrees), against 0.5 to 1; this was registered after the data existed.

Two recorded alternatives were tested beside the failure hypothesis (Extended Data Fig. 5). Edges with smaller adjacent overlap have wider replicate ranges, -0.388 (95% CI -0.593 to -0.132, 51 edges, p = 0.005, R² = 0.15; agrees), registered at -1 to 0. Rotatable anchor bonds are unresolved, 0.169 (95% CI -0.129 to 0.448, 51 edges, p = 0.234, R² = 0.0284; unverifiable), registered at 0 to 1. Doubling lambda windows narrows the range on 6 of 8 edges (95% CI 0.5 to 1, p = 0.289; agrees), registered at 0.5 to 1. Mean reduction is unresolved at 0.723 kcal/mol (95% CI -0.0784 to 1.55, 8 edges; unverifiable), registered at at least 0 kcal/mol. Edge selection is unrecorded, so narrowing may reflect regression to the mean. The sign-flipped control is unresolved at 0.238 kcal/mol (95% CI -0.807 to 1.02, 8 edges; agrees), registered at 0 kcal/mol.

### Two network remedies fail their nulls

An outlier-edge filter does not separate from random edge removal of equal size (Extended Data Fig. 7). The filter drops edges by magnitude and closure rules in an evaluation registered after the data existed. It removes about half the edges per replicate, then scores a ligand subset. For rank correlation, the share of random removals matching or beating the filter is 0.208 (95% CI 0.175 to 0.24, 529 draws; refuted), against 0 to 0.05. For error, that share is 0.166 (95% CI 0.137 to 0.196, 529 draws; refuted), registered at 0 to 0.05. These intervals resample Monte Carlo draws rather than replicates, measuring null precision only. Over replicates, rank correlation improves in 2 of 3 replicates (exact 95% CI 0.0943 to 0.992, p = 1; unverifiable), registered at 0.5 to 1. Error improves in 2 of 3 replicates (exact 95% CI 0.0943 to 0.992, p = 1; unverifiable), registered at 0.5 to 1. Random removal itself shifts rank correlation by -0.127 (95% CI -0.149 to -0.106, 529 draws; agrees), registered at at most 0.05.

The filter code passes its known answers. A null filter leaves the fit unchanged, with mean change 0 (95% CI 0 to 0, 3 replicates; agrees), registered at 0. Every replicate returns the same value, confirming only that the null path does nothing. The unfiltered fit reproduces documented replicate rank correlations within 0.000186 (95% CI 0.00015 to 0.000252, 3 replicates; agrees), against 0 to 0.001.

A fit weighted by between-replicate spread does not separate from permuted weights (Extended Data Fig. 8). This experiment is exploratory and was registered after the data existed after the filter result, carrying no confirmatory weight. For rank correlation, the share of permutations matching or beating spread weights is 0.562 (95% CI 0.545 to 0.578, 1000 draws; refuted), against 0 to 0.05. For error, that share is 0.204 (95% CI 0.192 to 0.216, 1000 draws; refuted), registered at 0 to 0.05. The permuted-weight control registered at most 0.05 and reads 0.0615 (95% CI 0.0521 to 0.0708, 1000 draws; refuted). Any reweighting thus raises rank correlation, making the spread comparison unreadable. Per fold, rank improvement is unresolved at 1 of 3 folds (exact 95% CI 0.0084 to 0.906, p = 1; unverifiable), registered at 0.5 to 1. Error reduction is also unresolved at 2 of 3 folds (exact 95% CI 0.0943 to 0.992, p = 1; unverifiable), registered at 0.5 to 1.

The spread-weight code passes its known answers. Zero spread weight returns the baseline fit, with mean change 0 (95% CI 0 to 0, 3 folds; agrees), registered at 0. The baseline reproduces documented replicate rank correlations within 0.000186 (95% CI 0.00015 to 0.000252, 3 folds; agrees), against 0 to 0.001.

### Water sampling inside the perturbation does not separate from replicate noise

The paired series shows no water-sampling effect beyond replicate noise (Fig. 4). Each edge ran three replicates with GCMC on and three with GCMC off at 2.5 ns per window. We follow the pre-run claim registrations. Rank correlation of on against off is 0.685 (95% CI 0.496 to 0.818, 51 edges, p = 0.0005, R² = 0.47; refuted), registered at 1. Rows are edge-replicates and the resampling unit is the edge. Registering perfect rank agreement fails at any noise, showing only that the arms differ. The mean arm difference tracks the edge replicate range, 0.631 (95% CI 0.416 to 0.795, 51 edges, p = 0.0005, R² = 0.398; refuted), registered at 0 (Extended Data Fig. 9). The registration treats this as replicate spread under another name. A random control gives -0.0786 (95% CI -0.339 to 0.177, 51 edges, p = 0.57, R² = 0.00619; agrees), registered at 0. The hydration test uses selected edges only and gives 0.771 (95% CI 0 to 1, 6 edges, p = 0.0965, R² = 0.595; agrees), registered at 0, spanning the whole positive range.

Dated replacements and single-run comparisons used post-data ranges and are provisional. Against the standard protocol, active sampling gives 0.845 (95% CI 0.608 to 0.967, 51 edges, p = 0.0005, R² = 0.714; agrees) against 0.5 to 1. Standard replicates give 0.751 (95% CI 0.509 to 0.927, 51 edges, p = 0.0005, R² = 0.564; agrees) against 0.5 to 1. The on-off pair is unresolved at 0.685 (95% CI 0.496 to 0.818, 51 edges, p = 0.0005, R² = 0.47; unverifiable) against 0.5 to 1. One sampler run against one standard run gives 0.711 (95% CI 0.469 to 0.879, 51 edges, p = 0.0005, R² = 0.506; unverifiable) against 0.5 to 1. Two standard runs give 0.751 (95% CI 0.509 to 0.927, 51 edges, p = 0.0005, R² = 0.564; agrees) against 0.5 to 1. At matched window length, one on-off pair gives 0.626 (95% CI 0.355 to 0.829, 51 edges, p = 0.0005, R² = 0.392; unverifiable) against 0.5 to 1. Two off runs give 0.769 (95% CI 0.595 to 0.882, 51 edges, p = 0.0005, R² = 0.591; agrees) against 0.5 to 1. Reading one run across two producers gives 1 (95% CI 1 to 1, 51 edges, p = 0.0005, R² = 1; agrees) against 1 to 1. A rotated standard run finds nothing, 0.218 (95% CI -0.0601 to 0.465, 51 edges, p = 0.128, R² = 0.0474; agrees) against 0.

Paired Spearman differences test correlation changes directly. Swapping a standard partner to GCMC changes agreement by -0.0397 (95% CI -0.358 to 0.276, 51 edges, p = 0.833; agrees) against 0. At matched window length, swapping GCMC-off to GCMC-on gives -0.143 (95% CI -0.357 to 0.0473, 51 edges, p = 0.185; agrees) against 0. Self-copy returns 0 (95% CI 0 to 0, 51 edges, p = 1; agrees) against 0. Rotated-partner control returns -0.0076 (95% CI -0.199 to 0.183, 51 edges, p = 0.932; agrees) against 0.

Closure claims use 20 cycles, every independent cycle of the network. The same cycles close badly with sampling on and off, 0.845 (95% CI 0.585 to 0.961, 20 cycles, p = 0.0005, R² = 0.714; refuted), registered at 0. What spoils closure is therefore untouched by water sampling. Closure change against within-arm spread gives 0.471 (95% CI -0.044 to 0.871, 20 cycles, p = 0.045, R² = 0.222; agrees), registered at 0. Its interval matches the control width, 0.0602 (95% CI -0.432 to 0.535, 20 cycles, p = 0.785, R² = 0.00362; agrees), registered at 0. Under that control registration, this correlation is unresolved and establishes neither seed noise nor a sampler effect. Cycles with larger formal errors close worse, 0.537 (95% CI 0.233 to 0.736, 20 cycles, p = 0.0015, R² = 0.288; refuted), registered at 0. This identifies bad cycles without calibrating error scale.

In the attempt-rate sweep, each arm runs one replicate on a few edges. The sweep includes the reference arm at zero self-difference by construction. Difference correlations with attempts, -0.731 (95% CI -0.929 to -0.596, 6 edges, p = 0.0005, R² = 0.535; refuted), registered at 0, are thus partly built in. Correlations with wall time behave alike, -0.528 (95% CI -0.809 to -0.281, 6 edges, p = 0.0085, R² = 0.278; refuted), registered at 0. By registration, the reference rate of one move every 1 ps is not shown to be converged. The setting sweep against hydration gives 0.801 (95% CI 0.174 to 0.893, 6 edges, p = 0.019, R² = 0.641; refuted), registered at 0, from one replicate per arm.

### Accuracy against experiment

Against experiment, our replica-exchange pooled fit and a published reference run both include the published correlation in their intervals. The cohort is the compound series, scored by Pearson correlation against measured binding free energy. Our replica-exchange fit gives 0.439 (95% CI 0.17 to 0.646, 32 ligands, p = 0.004, R² = 0.193; agrees), registered at 0.426. The published run gives 0.639 (95% CI 0.404 to 0.808, 32 ligands, p = 0.0005, R² = 0.408; agrees), registered at 0.426. Their intervals overlap without a difference test, so this comparison cannot rank engines. On the same network they disagree: per edge 0.0292 (95% CI -0.245 to 0.587, 52 edges, p = 0.833, R² = 0.000855; refuted), registered at 0.9, and per ligand -0.0259 (95% CI -0.375 to 0.724, 32 ligands, p = 0.888, R² = 0.000668; refuted), registered at 0.9. Both registrations used the published engine uncertainties. Refutation implies that at least one engine uncertainty estimate misstates its own error.

### Standard-series accuracy against experiment and size baseline

Against experiment on standard EV-A71 2A (Fig. 6), pooled FEP exceeds size. Paired differences are 0.59 (95% CI 0.113 to 1.01, 32 ligands, p = 0.048; refuted) on Pearson against 0, and 0.601 (95% CI 0.0404 to 1.05, 32 ligands, p = 0.035; refuted) on Spearman against 0. Against docking, Pearson (-0.115 (95% CI -0.388 to 0.122, 32 ligands, p = 0.334; agrees) vs 0), Spearman (-0.129 (95% CI -0.403 to 0.101, 32 ligands, p = 0.268; agrees) vs 0) and MAE (0.185 (95% CI -0.00336 to 0.377, 32 ligands, p = 0.0715; agrees) vs 0) differences stay unresolved.

| check or series | estimate [95% CI] verdict | registered |
|---|---|---|
| self-copy MAE | 0 [0, 0, p = 1] agrees | 0 |
| rep1 Spearman | 0.696 [0.432, 0.86, p = 0.0005] agrees | 0.696 |
| permuted exp | -0.0513 [-0.414, 0.332, p = 0.793] agrees | 0 |
| size Spearman | -0.0663 [-0.399, 0.309, p = 0.72] agrees | 0 |
| size Pearson | -0.0664 [-0.381, 0.287, p = 0.719] agrees | 0 |
| docking Spearman | 0.665 [0.345, 0.861, p = 0.0005] agrees | 0.665 |
| docking Pearson | 0.639 [0.404, 0.808, p = 0.0005] agrees | 0.639 |
| pooled Pearson | 0.524 [0.259, 0.708, p = 0.0015] unverifiable | 0.4 to 1 |
| pooled Spearman | 0.535 [0.199, 0.774, p = 0.0035] unverifiable | 0.4 to 1 |
| rep1 Pearson | 0.686 [0.483, 0.836, p = 0.0005] agrees | 0.4 to 1 |
| rep1 Spearman | 0.696 [0.432, 0.86, p = 0.0005] agrees | 0.4 to 1 |
| rep2 Pearson | 0.0828 [-0.424, 0.449, p = 0.68] unverifiable | 0.4 to 1 |
| rep2 Spearman | -0.0609 [-0.454, 0.344, p = 0.743] refuted | 0.4 to 1 |
| rep3 Pearson | 0.178 [-0.218, 0.488, p = 0.343] unverifiable | 0.4 to 1 |
| rep3 Spearman | 0.0422 [-0.354, 0.423, p = 0.81] unverifiable | 0.4 to 1 |
| pooled partial | 0.538 [0.226, 0.767, p = 0.0025] unverifiable | 0.3 to 1 |
| docking partial | 0.664 [0.375, 0.873, p = 0.0005] agrees | 0.3 to 1 |

### Water regimes and cross-engine benchmark across water_set

Across `water_set` (Fig. 7), active-GCMC FEP+ 21-4 lowers per-target ligand RMSE against no-GCMC OpenFE 2024 on 7 of 8 targets (95% CI 0.625 to 1, p = 0.0703; agrees), registered at 0.5 to 1. Edge-error differences over targets remain unresolved across all edges (-0.329 kcal/mol (95% CI -0.842 to 0.075, 8 targets; unverifiable), registered at at most 0 kcal/mol). They are also unresolved on labile and dewet structural edges (-0.452 kcal/mol (95% CI -1.72 to 0.0421, 4 targets; unverifiable), registered at at most 0 kcal/mol). On EV-A71 2A edges, pre-perturbation GCMC hydration scores do not resolve crystallographic water changes (-0.00558 (95% CI -0.301 to 0.256, 52 edges, p = 0.968, R² = 0.000031; unverifiable), registered at 0 to 1).

All benchmark targets pass C-alpha superposition within one Å (8 of 8 targets (exact 95% CI 0.631 to 1, p = 0.00781; agrees), registered at 0.6 to 1). Self-edges displace 0 (95% CI 0 to 0, 8 targets; agrees), registered at 0. Heavy-atom change does not explain OpenFE edge errors (-0.0947 (95% CI -0.428 to 0.138, 8 targets, p = 0.52, R² = 0.00898; agrees), registered at 0). A permuted regime control tracks nothing (-0.0291 (95% CI -0.267 to 0.214, 8 targets, p = 0.771, R² = 0.000845; agrees), registered at 0). Target hsp90_kung (3RLP) shows the widest cross-engine gap and carries 3 labile, 6 dewet structural and 4 intact structural edges.

### Seeded rerun recovery of previously failing edges

Rerunning failing EV-A71 2A edges under the seeded pipeline recovers every edge. All rerun edges exist in the manifest (9 of 9 edges (exact 95% CI 0.664 to 1, p = 0.00391; agrees), registered at 0.6 to 1). Every failing edge yields three accepted replicates in 9 of 9 edges (exact 95% CI 0.664 to 1, p = 0.00391; agrees), registered at 0.6 to 1. Free-leg minimisation failures never recur in 9 of 9 edges (exact 95% CI 0.664 to 1, p = 0.00391; agrees), registered at 0.6 to 1. Replicates carry distinct seeds and frames in 9 of 9 edges (exact 95% CI 0.664 to 1, p = 0.00391; agrees), registered at 0.6 to 1. Because all edges passed, the acceptance control is undefined (unverifiable, registered at 0).

### Titration pilot on one buried water site

A two-seed Grand Canonical Integration titration on buried water site HS001 of structure x7259a exposes kinetic trapping within single windows (Fig. 5). The titration probes a 4 Å sphere across 36 windows. At low Adams values, the first seed passes its leak bound (0.024 waters (95% CI 0.014 to 0.0347, 15 blocks; agrees) against at most 0.1 waters). The second seed leaves that leak bound unresolved (0.0613 waters (95% CI 0.022 to 0.113, 15 blocks; unverifiable) against at most 0.1 waters). Near equilibrium -8.04, water fills the site in 5 of 5 blocks (95% CI 1 to 1; agrees) against 0.9 to 1. Single-seed monotonicity bounds remain unresolved, whereas pooling seeds falsifies adjacent-window monotonicity (0.743 (95% CI 0.6 to 0.886, 35 pairs; refuted) against 0.9 to 1). This confirms kinetic trapping rather than pure seed noise. Across 36 windows, seed agreement and mean offset stay unresolved against the shuffled control.

| GCI titration check | estimate [95% CI] verdict | registered |
|---|---|---|
| seed one monotonic | 29 of 35 [0.714, 0.943] unverifiable | 0.9 to 1 |
| seed two monotonic | 28 of 35 [0.657, 0.914] unverifiable | 0.9 to 1 |
| two-seed rank agreement | 0.827 [0.65, 0.921, p = 0.0005] unverifiable | 0.9 to 1 |
| mean seed difference | -0.0403 waters [-0.172, 0.106] unverifiable | -0.1 to 0.1 waters |
| shuffled-seed control | -0.0313 [-0.365, 0.319, p = 0.849] agrees | -0.6 to 0.6 |

### Stage-1 OpenFE RelativeHybridTopologyProtocol validation on hsp90_kung

Stage-1 `openfe 1.10.0` validation on hsp90_kung (3RLP) stages 13 of 13 edges (exact 95% CI 0.753 to 1, p = 0.000244; agrees) across three hydration modes with zero charge change, registered at 0.7 to 1. Calibrated Loch placement (2,000 attempts per cycle, 0.2 ps cadence, 0.5 ns) averages 470 (95% CI 427 to 509, 8 S0 runs; agrees) moves against at least 50. All placement runs clear the exchange floor (8 of 8 S0 runs (exact 95% CI 0.631 to 1, p = 0.00781; agrees) against 0.6 to 1). Across the 9 tasks slice (Fig. 8), 9 of 9 tasks (exact 95% CI 0.664 to 1, p = 0.00391; agrees) pass acceptance checks against 0.65 to 1 in 4.44 GPU-h. Minimum adjacent overlap clears 0.03 on 8 of 9 tasks (exact 95% CI 0.518 to 0.997, p = 0.0391; unverifiable) against 0.65 to 1, missing one `gcmc_seeded` ring-breaking task.

| validation control | estimate [95% CI] verdict | registered |
|---|---|---|
| corrupted twin refusal | 8 of 8 [0.631, 1, p = 0.00781] agrees | 0.6 to 1 |
| clean twin acceptance | 0 of 8 [0, 0.369, p = 0.00781] agrees | 0 to 0.4 |
| staging random control | 0.253 [-0.443, 0.739, p = 0.406] unverifiable | 0 |
| slice random control | -0.0667 [-0.893, 0.744, p = 0.888] unverifiable | 0 |

### Grand Canonical Integration regime diagnostic and replica exchange

Archived independent GCI sweeps suffer non-monotonic inversions that shift integrated binding free energies, whereas adjacent Adams replica exchange restores monotonic transitions (Ross et al. 2017; Hatch et al. 2025). Every archived 5 ns sweep across EV-A71 2A and CRY1 (6KX6) shows strict inversions (9 of 9 sweeps (exact 95% CI 0.664 to 1, p = 0.00391; agrees) against 0.65 to 1). These shift integrated free energies by 0.55 kcal/mol (95% CI 0.289 to 0.813, 9 sweeps; agrees) against at least 0.05 kcal/mol. Adjacent Adams replica exchange on HS001 restores monotonic pairs in 35 of 35 pairs (95% CI 1 to 1; agrees) against 0.9 to 1.

Across independent protein families (Extended Data Fig. 10), crystallographic sites map with zero solute clash (9 of 9 receptors (exact 95% CI 0.664 to 1, p = 0.00391; agrees) against 0.65 to 1). A three-receptor 1.0 ns slice completes cleanly (3 of 3 receptors (95% CI 1 to 1; agrees) against 0.9 to 1), with 108 of 108 windows (95% CI 1 to 1; agrees) passing handoff checks (0.9 to 1). On EV-A71 2A HS005 (Extended Data Fig. 11), 36 of 36 windows (exact 95% CI 0.903 to 1, p = 2.91e-11; agrees) pass validity checks (0.85 to 1). HS005 fails low-Adams leak (0.742 waters (95% CI 0.355 to 1.08, 3 windows; refuted) against at most 0.1 waters) and monotonicity (24 of 35 pairs (95% CI 0.514 to 0.829; refuted) against 0.9 to 1). Leak differences between groove taf12 and enclosed cavities remain unresolved (0.25 waters (95% CI -0.0274 to 0.522, 9 windows; unverifiable) against at least 0.05 waters).

| GCI diagnostic control | estimate [95% CI] verdict | registered |
|---|---|---|
| analytical recovery | 8 of 8 [0.631, 1, p = 0.00781] agrees | 0.6 to 1 |
| inverted refusal | 8 of 8 [0.631, 1, p = 0.00781] agrees | 0.6 to 1 |
| enclosure vs angle | -0.521 [-0.974, 0.309, p = 0.161] unverifiable | -1 to -0.2 |
| permuted control | 0.0756 [-0.821, 0.763, p = 0.853] unverifiable | 0 |

### Grand Canonical Integration boundary and hyperparameter calibration

On a 30 Å bulk TIP3P water sphere, an unrestrained permeable boundary leaks at low Adams values, whereas an impermeable wall fails physical calibration (Fig. 9). The unrestrained sphere leaks in 8 of 8 seeds (exact 95% CI 0.631 to 1, p = 0.00781; agrees) against 0.6 to 1. It exceeds the restrained sphere by 2.11 waters (95% CI 1.59 to 2.76, 8 seeds; agrees) against at least 1 waters. Adding an impermeable wall fails zero-transfer recovery (0 of 8 seeds (exact 95% CI 0 to 0.369, p = 0.00781; refuted) against 0.6 to 1). It also fails bulk-density calibration (1 of 8 seeds (exact 95% CI 0.00316 to 0.527, p = 0.0703; refuted) against 0.6 to 1), leaving low-Adams leak unresolved (5 of 8 seeds (exact 95% CI 0.245 to 0.915, p = 0.727; unverifiable) against 0.6 to 1).

Bidirectional switching on HS001 reveals hysteresis that slower switching reduces (Fig. 10). Fast 5 cycles switching leaves a window gap of 1.11 waters (95% CI 0.924 to 1.28, 36 windows; agrees) against at least 0.05 waters. Slow 25 cycles switching lowers it by 0.417 waters (95% CI 0.243 to 0.598, 36 windows; agrees) against at least 0.02 waters. Equilibration truncation (Grossfield et al. 2019) shifts transition occupancy by 0.112 waters (95% CI 0.0495 to 0.179, 8 seeds; agrees) against at least 0.01 waters. At 8.0 ps, 400 attempts achieves 0.893 (95% CI 0.821 to 0.946, 8 seeds; agrees) monotonicity against 0.7 to 1. At 2,000 attempts, monotonicity is 0.839 (95% CI 0.768 to 0.911, 8 seeds; agrees) against 0.75 to 1. Raising attempts fails to boost effective sample count, -4.48 (95% CI -8.94 to 0.224, 8 seeds; refuted) against at least 1, showing protein relaxation is rate-limiting. Degenerate bulk (`unverifiable` vs 1) and hysteresis (`unverifiable` vs 1) checks return no estimate.

| GCI calibration check | estimate [95% CI] verdict | registered |
|---|---|---|
| cadence 8.0 ps vs 0.5 ps Neff | 1.09 [-3.37, 5.71] unverifiable | at least 1 |
| slow ramp hysteresis count | 6 of 8 [0.349, 0.968, p = 0.289] unverifiable | 0.6 to 1 |
| hysteresis area reduction | 4.46 waters [-1.87, 10.2] unverifiable | at least 0.5 waters |
| self-identity dG | 1 [1, 1, p = 0.0005] agrees | 1 |
| shuffled window control | 0.126 [-0.193, 0.439, p = 0.45] agrees | -0.5 to 0.5 |

### Multi-replica GCMC site consistency on EV-A71 2A and CRY1

Multi-replica GCMC runs on EV-A71 2A reproduce site occupancy ranks across replicas and show ligand-discriminating signal in localized pocket neighborhoods (Fig. 11). Protocol audits pass across 32 of 32 ligands (exact 95% CI 0.891 to 1, p = 4.66e-10; agrees) against 0.85 to 1. Across 33 sites, pairwise rank correlation averages 0.727 (95% CI 0.688 to 0.764, 32 ligands; agrees) against 0.65 to 1. Three-replica half-averages correlate at 0.862 (95% CI 0.839 to 0.886, 32 ligands; agrees) against 0.75 to 1. Within-ligand pooled standard deviation of total occupancy is 0.809 (95% CI 0.729 to 0.908, 32 ligands; agrees) against 0.4 to 2.

Whole-pocket fingerprints fail leave-one-replica-out identification at 0.125 (95% CI 0.0573 to 0.193, 32 ligands; refuted) against 0.5 to 1. Ligands beat 1/32 chance on 11 of 32 ligands (exact 95% CI 0.186 to 0.532, p = 0.11; agrees) against 0.15 to 0.65. Localized neighborhoods discriminate ligands above replicate noise in 5 of 17 neighborhoods (95% CI 0.118 to 0.529; agrees) against 0.1 to 0.7. On cryptochrome CRY1 (6KX6), replicas recover 9 crystal waters within 1.5 Å in 15 of 16 replicas (exact 95% CI 0.698 to 0.998, p = 0.000519; agrees) against 0.6 to 1. Cluster precision stays low at 0.031 (95% CI 0.0295 to 0.0321, 16 replicas; agrees) against 0 to 0.1. Consensus occupancies across 98 Loch and 124 grand sites (Samways et al. 2020) agree within 0.0161 (95% CI -0.00689 to 0.0404, 222 sites; agrees) against -0.08 to 0.08.

| site consistency check | estimate [95% CI] verdict | registered |
|---|---|---|
| EV-A71 overlap vs ICC | 0.481 [0.135, 0.747, p = 0.005] unverifiable | 0.2 to 1 |
| CRY1 support vs occ | 0.219 [0.0865, 0.345, p = 0.0015] unverifiable | 0.15 to 1 |
| EV-A71 total occ check | 1 [1, 1, p = 0.0005] agrees | 1 |
| EV-A71 site occ check | 1 [1, 1, p = 0.0005] agrees | 1 |
| CRY1 F1 check | 1 [1, 1, p = 0.0005] agrees | 0.95 to 1 |
| CRY1 member check | 222 of 222 [1, 1] agrees | 1 |
| EV-A71 ligand control | -0.124 [-0.461, 0.232, p = 0.515] agrees | 0 |
| EV-A71 site control | 0.0638 [-0.3, 0.425, p = 0.729] agrees | 0 |
| CRY1 site control | 0.026 [-0.101, 0.163, p = 0.7] agrees | 0 |

## Discussion

The workflow places water and runs a campaign end to end. It is not yet shown to improve a free-energy calculation inside one engine.

No completed EV-A71 2A arm ran without GCMC seeding, so no comparison isolates the water stage.

All completed EV-A71 2A replicates of an edge started from one frame, and no seed was recorded for any leg. The placement seed and the Adams value of the paired series are also unrecorded. The completed campaign therefore gives no information about sensitivity to water placement.

The placement scores come from a separate receptor cohort and an apo receptor, and the F1 is low in absolute terms. A placement score is not a binding score.

The standard series carries a free-leg frame defect from preparation script 3195ef9b, corrected in commit 9fc64e8. The paired series used 8c5add16, and neither completed campaign used the final fix 7d23809. The failures do not explain the outlier edges.

Receptor protonation is not recorded, and no pKa prediction was used.

Neither network remedy separates from its null. The paired comparison with the standard protocol mixes replicate means with single runs and confounds window length and preparation version. Paired Spearman difference tests stay within replicate noise.

The water sampling cost is measured at 2.39x whole-task runtime from accounting records rather than adjudicated as a claim.

### Work needed, and what each piece would decide

Standard-series accuracy, paired Spearman difference tests, seeded rerun recovery, `csbrt` validation, and the water-regime atlas are complete. Stage-1 OpenFE on hsp90_kung (3RLP, 13 of 13 edges, 9 of 9 tasks at 4.44 GPU-h), GCI calibration, and site consistency are also complete. Two controlled tests remain to isolate water-stage effects within one engine.

First, the Stage-2 multi-replicate OpenFE campaign on hsp90_kung (3RLP) across `unseeded_dry`, `crystal_retained` and `gcmc_seeded`. It carries 3 labile, 6 dewet structural and 4 intact structural edges (projected 1,047 to 1,170 GPU-h). Stage-2 uses 22 lambda windows on the two ring-breaking edges to resolve the Stage-1 overlap shortfall.

Second, an unseeded EV-A71 2A baseline without GCMC. Extending seeded replicates across the full network will isolate water placement on the protease. Measured per-run SOMD2 costs are 3.62 GPU-h (95% CI 3.54 to 3.7, 51 edges; agrees) against 2 to 6 GPU-h, and 1.68 GPU-h (95% CI 1.6 to 1.76, 42 edges; agrees) against 1 to 3 GPU-h.

The seeded replicate design starts each replicate from its own placement run rather than one shared frame, applying a recorded seed. The first chosen frame matches the completed campaign's frame in 25 of 25 ligands (exact 95% CI 0.863 to 1, p = 5.96e-08; agrees), registered at 0.8 to 1. Each ligand has three distinct placement runs in 25 of 25 ligands (exact 95% CI 0.863 to 1, p = 5.96e-08; agrees), registered at 0.8 to 1. Their final frames differ in site occupancy in 25 of 25 ligands (exact 95% CI 0.863 to 1, p = 5.96e-08; agrees), registered at 0.5 to 1. Mean differing sites per pair is 12.2 sites (95% CI 11.5 to 13, 25 ligands; agrees), registered at at least 1 sites. A frame against itself differs nowhere, 0 sites (95% CI 0 to 0, 25 ligands; agrees), registered at 0 sites. A random control does not track that difference, -0.245 (95% CI -0.601 to 0.166, 25 ligands, p = 0.234, R² = 0.06; agrees), registered at 0.

The Stage-2 multi-replicate OpenFE campaign on hsp90_kung (3RLP) across `unseeded_dry`, `crystal_retained` and `gcmc_seeded` is staged (1,047 to 1,170 GPU-h) with 22 lambda windows on the two ring-breaking edges.

A control without GCMC on the full EV-A71 2A network is planned, and it has no result yet.

## Closing

The `csbrt` workflow validates 8 of 8 targets of `water_set` against 0.6 to 1 (agrees). Rerunning failing protease edges recovers 9 of 9 edges against 0.6 to 1 (agrees). Completed replicates started from one frame in 51 of 51 edges against 0.9 to 1 (agrees), with median range 0.332 kcal/mol against 0.33 kcal/mol (agrees). Adams replica exchange restores 35 of 35 pairs against 0.9 to 1 (agrees). Multi-replica EV-A71 2A runs reproduce site ranks (0.727) against 0.65 to 1 (agrees). No completed test isolates the water stage in one engine.

## Methods

**Series, kept apart.** Water placement samples water around each ligand before perturbation. The standard series runs three replicates without replica exchange; the paired series runs GCMC on and off; a replica-exchange series carries the accuracy comparison. Records are never merged.

**Water placement and site consistency.** Placement runs in a 10 Å sphere with 45 buffers at -6.09 kcal/mol without bulk moves, using a 2 fs timestep, PME (12 Å cutoff) and 1 bar pressure stage. Site consistency compares 6 EV-A71 2A replicas across 33 sites and 12 `grand` (Samways et al. 2020) against 4 Loch replicas on CRY1 (6KX6).

**SOMD2 settings (EV-A71 2A).** Ligands use AM1-BCC and GAFF2; protein uses ff14SB in TIP3P with 10 Å padding via BioSimSpace 2026.1.0 and AmberTools 24.8. Legs run in somd2 2026.1.0 (NPT, 300 K, 1 atm, barostat 25 steps, 4 fs timestep, HMR 1.5 (Hopkins et al. 2015), PME 7.5 Å, 11 windows, 100 ps equilibration at 2 fs, 1 ps writes). Standard runs 5 ns (3195ef9b); paired runs 2.5 ns (8c5add16) with GCMC in a 10 Å sphere (45 buffers, -6.09 kcal/mol, 30.345 cubic Å, 1 ps interval).

**OpenFE RelativeHybridTopologyProtocol (3RLP).** Consolidated `csbrt` (e8f29ce) runs `openfe 1.10.0` HREX in OpenMM (Eastman et al. 2017) across `unseeded_dry`, `crystal_retained` and `gcmc_seeded` (1.0 nm complex, 1.5 nm solvent, 3.0 amu HMR); `gcmc_active` inside NPT `MultiStateSampler` is refused. Stage-1 runs 0.1 ns plus 0.25 ns; Stage-2 uses 1.0 ns plus 5.0 ns and 22 windows on ring-breaking edges. Calibrated Loch seeding runs 2,000 attempts every 0.2 ps for 0.5 ns.

**Grand Canonical Integration.** Titrations follow Adams formalism (Adams 1974; Adams 1975; Ross et al. 2017) in 4 Å spheres with 100 buffers across 5 ns archived sweeps and 1.0 ns Stage-B sweeps. Bulk calibration compares impermeable walls against permeable boundaries in a 30 Å box; HS001 sweeps vary cadence (0.5 ps vs 8.0 ps), attempts (400 vs 2,000), equilibration truncation (Grossfield et al. 2019), and switching rate (5 cycles vs 25 cycles).

**Analysis and statistics.** Edge free energies use MBAR (Shirts and Chodera 2008); ligand values use weighted least squares. Claims register in context.toml and adjudicate via claimcheck in Snakemake (Mölder et al. 2021). Intervals use 95% bootstrap or exact Clopper-Pearson bounds (Clopper and Pearson 1934) with two-sided binomial p against one half. A claim agrees, is refuted or is unverifiable against its registered target. We read every result in this document at build time from the claims.json files named in atom_claims.tsv: 201 claims from 17 claims files. Protocol constants live in config/constants.toml with each source path. The verdicts use these digests of claimcheck relate.py: 34b19117227b60b0 (claimcheck commit 37339cc; 5 files), 03129ffa0ca72065 (claimcheck commit 7203a90; 3 files), 0675db6ae7ceaf7c (claimcheck commit bf6af30; 3 files), 06a53c4bf7088d50 (claimcheck commit 96b9697; 2 files), b25c2aed2a2ccd2a (claimcheck commit afc00fa; 2 files), a9d417e6b019eb09 (claimcheck commit 7211614; 2 files). Results/digests.tsv lists each checker and context.toml digest. Results/tokens.tsv lists every printed token and its source. Each rebuild re-reads every claims file and stops if any verdict changes.

## Figure legends

**Fig. 1 | Stages of the water-preparation workflow.** Solid boxes show completed stages; dashed boxes show pending stages. Schematic; no data.

![Fig. 1](results/figs/F1_workflow.png)
<!-- caption sidecar: none -->

**Fig. 2 | Water placement against deposited crystal waters, free run.** Separate receptor cohort, 14 receptors with deposited waters. One point is one receptor plotting placed-site F1 against random F1 within 1.4 Å. No error bars are drawn. Placement wins on 11 of 14 receptors against 0.5 to 1 (agrees).

![Fig. 2](/home/ben/code/projects/water-network/experiments/gcmc_placement_f1/figures/claims/P1_gcmc_f1_beats_random_free.png)
<!-- caption sidecar: /home/ben/code/projects/water-network/experiments/gcmc_placement_f1/figures/claims/P1_gcmc_f1_beats_random_free.commentary.md -->

**Fig. 3 | Replicate against replicate in the standard series.** Standard EV-A71 2A series, 51 edges. One point is one edge plotting replicate one against replicate two (blue circles) or replicate three (red squares); grey line is y = x. No error bars are drawn. Median range is 0.332 kcal/mol against 0.33 kcal/mol (agrees); 5 of 51 edges exceed 2 kcal/mol.

![Fig. 3](/home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter/figures/replicate_scatter.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter/figures/replicate_scatter.commentary.md -->

**Fig. 4 | Water sampling on against off in the paired series.** Paired EV-A71 2A series, 51 edges. One point is one edge-replicate plotting GCMC-on against GCMC-off free energy; line is y = x. No error bars are drawn. Rank correlation is 0.685 against 1 (refuted), reflecting noise rather than reordering.

![Fig. 4](/home/ben/code/projects/water-network/gcmc-miel/gcmc_ab/figures/claims/G1_gcmc_does_not_reorder.png)
<!-- caption sidecar: /home/ben/code/projects/water-network/gcmc-miel/gcmc_ab/figures/claims/G1_gcmc_does_not_reorder.commentary.md -->

**Fig. 5 | Grand Canonical Integration titration of buried water site HS001.** EV-A71 2A x7259a, site HS001 (4 Å sphere, 36 windows). One point is mean water count; error bars are block standard deviations. Red dashed line marks -8.04; grey dotted line marks 0.1 waters. Low-Adams mean is 0.024 waters against at most 0.1 waters (agrees).

![Fig. 5](/home/ben/code/projects/free-energy/experiments/ev71_gci_titration_pilot/figures/gci_titration.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/ev71_gci_titration_pilot/figures/gci_titration.commentary.md -->

**Fig. 6 | Standard-series pooled fit and published reference against experiment.** EV-A71 2A standard series, 32 ligands. One point is one ligand: measured versus mean-centred pooled FEP (circles) or published docking (grey triangles); solid line is y = x. No error bars are drawn. Paired Pearson difference is -0.115 against 0 (agrees).

![Fig. 6](/home/ben/code/projects/free-energy/experiments/ev71_standard_accuracy/figures/standard_vs_exp.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/ev71_standard_accuracy/figures/standard_vs_exp.commentary.md -->

**Fig. 7 | No-GCMC OpenFE versus active-GCMC FEP+ edge errors by water regime.** Public water_set benchmark, 8 targets. One point is one edge plotting OpenFE 2024 against FEP+ 21-4 error; dashed line is y = x. Markers: vermilion circles labile, orange squares dewet, blue triangles intact. FEP+ lowers ligand RMSE on 7 of 8 targets against 0.5 to 1 (agrees).

![Fig. 7](/home/ben/code/projects/free-energy/experiments/water_regime_atlas/figures/openfe_vs_fepplus_by_regime.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/water_regime_atlas/figures/openfe_vs_fepplus_by_regime.commentary.md -->

**Fig. 8 | Minimum adjacent MBAR state overlap across Stage-1 OpenFE slice tasks.** Target hsp90_kung (3RLP), 9 tasks. One bar is minimum adjacent MBAR overlap; no error bars are drawn. Grey is unseeded_dry, blue is crystal_retained, red is gcmc_seeded; dashed line is 0.03. Tasks clear the floor on 8 of 9 tasks against 0.65 to 1 (unverifiable).

![Fig. 8](/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_openfe/figures/openfe_slice_overlaps.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/hsp90_3rlp_openfe/figures/openfe_slice_overlaps.commentary.md -->

**Fig. 9 | Bulk TIP3P water sphere calibration with and without boundary walls.** Cubic 30 Å TIP3P box, 8 seeds, 4 Å sphere. Green circles (solid) show impermeable wall; purple squares (dashed) show permeable boundary; dotted line is -8.04 (8.834 waters). Error bars are seed standard deviations. Permeable sphere leaks in 8 of 8 seeds against 0.6 to 1 (agrees).

![Fig. 9](/home/ben/code/projects/free-energy/experiments/gci_hyperparam_calibration/figures/bulk_tip3p_known_good.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/gci_hyperparam_calibration/figures/bulk_tip3p_known_good.commentary.md -->

**Fig. 10 | Bidirectional Adams switching hysteresis on EV-A71 2A site HS001.** EV-A71 2A x7259a HS001, 36 windows and 8 seeds. Points are seed-mean occupancies; no error bars are drawn. Orange circles: fast ramp (5 cycles); blue squares: slow ramp (25 cycles); solid forward, dashed reverse. Fast gap is 1.11 waters against at least 0.05 waters (agrees).

![Fig. 10](/home/ben/code/projects/free-energy/experiments/gci_hyperparam_calibration/figures/hs001_hysteresis_ramps.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/gci_hyperparam_calibration/figures/hs001_hysteresis_ramps.commentary.md -->

**Fig. 11 | Multi-replica GCMC site-rank reproducibility on EV-A71 2A.** EV-A71 2A series, 32 ligands, 33 sites, 6 replicas. One point is one ligand: pairwise versus split-half Spearman; dashed line is y = x. Blue circles exceed 1/32 chance; vermilion squares do not. No error bars. Mean pairwise rank correlation is 0.727 against 0.65 to 1 (agrees).

![Fig. 11](/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/corpus/ev71_gcmc_consistency/figures/ev71_site_reproducibility.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/corpus/ev71_gcmc_consistency/figures/ev71_site_reproducibility.commentary.md -->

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

**Extended Data Fig. 1 | Water placement F1 in absolute terms, free run.** Free-run water placement F1 per receptor across 14 receptors. Mean is 0.244 against 0 to 0.5 (agrees), showing weak absolute recovery.

![Extended Data Fig. 1](/home/ben/code/projects/water-network/experiments/gcmc_placement_f1/figures/claims/P3_gcmc_f1_is_below_half_free.png)
<!-- caption sidecar: /home/ben/code/projects/water-network/experiments/gcmc_placement_f1/figures/claims/P3_gcmc_f1_is_below_half_free.commentary.md -->

**Extended Data Fig. 2 | Water placement against deposited crystal waters, frozen run.** Frozen-protein placement versus polar-contact standard, 4 receptors. Placement wins on 4 of 4 receptors against 0.5 to 1 (agrees).

![Extended Data Fig. 2](/home/ben/code/projects/water-network/experiments/gcmc_placement_f1/figures/claims/P2_gcmc_f1_beats_standard_frozen.png)
<!-- caption sidecar: /home/ben/code/projects/water-network/experiments/gcmc_placement_f1/figures/claims/P2_gcmc_f1_beats_standard_frozen.commentary.md -->

**Extended Data Fig. 3 | Placed sites against the sites plain molecular dynamics keeps wet.** One point is one receptor of 9 receptors over candidate sites only. Placement beats label permutation on 8 of 9 receptors against 0.5 to 1 (agrees).

![Extended Data Fig. 3](/home/ben/code/projects/water-network/experiments/gcmc_md_classification/figures/claims/P1_gcmc_f1_beats_the_permutation_null.png)
<!-- caption sidecar: /home/ben/code/projects/water-network/experiments/gcmc_md_classification/figures/claims/P1_gcmc_f1_beats_the_permutation_null.commentary.md -->

**Extended Data Fig. 4 | Formal MBAR standard errors across edge-replicates of the standard series.** Formal MBAR standard error across 153 edge-replicates. Median is 0.0686 kcal/mol against 0.069 kcal/mol (agrees); edge-clustered interval appears in text.

![Extended Data Fig. 4](/home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter/figures/claims/D1_median_mbar_uncertainty_is_0p069.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter/figures/claims/D1_median_mbar_uncertainty_is_0p069.commentary.md -->

**Extended Data Fig. 5 | Lambda overlap against replicate range in the standard series.** One point is one edge of 51 edges: minimum adjacent overlap versus replicate range. Rank correlation is -0.388 against -1 to 0 (agrees).

![Extended Data Fig. 5](/home/ben/code/projects/free-energy/experiments/ev71_outlier_edge_diagnostic/figures/claims/O6_lower_lambda_overlap_wider_replicate_range.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/ev71_outlier_edge_diagnostic/figures/claims/O6_lower_lambda_overlap_wider_replicate_range.commentary.md -->

**Extended Data Fig. 6 | Outlier edges against free-leg minimisation failures.** Standard-series outlier edges, 5 edges. Edges carrying a constraint-class free-leg failure total 0 of 5 edges against 0.8 to 1 (refuted).

![Extended Data Fig. 6](/home/ben/code/projects/free-energy/experiments/ev71_outlier_edge_diagnostic/figures/claims/O2_outlier_edges_are_failed_free_leg_edges.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/ev71_outlier_edge_diagnostic/figures/claims/O2_outlier_edges_are_failed_free_leg_edges.commentary.md -->

**Extended Data Fig. 7 | Outlier-edge filter against random edge removal on rank correlation.** Share of random same-size removals beating the filter, registered after the data existed. Share is 0.208 against 0 to 0.05 (refuted), resampling Monte Carlo draws.

![Extended Data Fig. 7](/home/ben/code/projects/free-energy/experiments/fep_edge_filter_retrospective/figures/claims/M1_filter_beats_random_removal_on_spearman_POSTHOC.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/fep_edge_filter_retrospective/figures/claims/M1_filter_beats_random_removal_on_spearman_POSTHOC.commentary.md -->

**Extended Data Fig. 8 | Spread-weighted network fit against permuted weights on rank correlation.** Exploratory spread weighting, registered after the data existed. Share of permutations beating spread weights is 0.562 against 0 to 0.05 (refuted).

![Extended Data Fig. 8](/home/ben/code/projects/free-energy/experiments/fep_spread_weighted_fit_exploratory/figures/claims/M1_spread_weights_beat_permuted_weights_on_spearman_EXPLORATORY.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/fep_spread_weighted_fit_exploratory/figures/claims/M1_spread_weights_beat_permuted_weights_on_spearman_EXPLORATORY.commentary.md -->

**Extended Data Fig. 9 | On-off difference against replicate range in the paired series.** Paired series, 51 edges. One point is one edge: mean arm difference versus max replicate range; line is y = x. Rank correlation is 0.631 against 0 (refuted).

![Extended Data Fig. 9](/home/ben/code/projects/water-network/gcmc-miel/gcmc_ab/figures/claims/G3_effect_is_just_noise.png)
<!-- caption sidecar: /home/ben/code/projects/water-network/gcmc-miel/gcmc_ab/figures/claims/G3_effect_is_just_noise.commentary.md -->

**Extended Data Fig. 10 | Pocket enclosure versus boundary open solid angle across independent protein families.** Pocket sites (4 Å sphere) across 9 receptors: solute heavy atoms versus open solid-angle fraction out to 6.0 Å. Green circles: single-water cavities; blue squares: multi-water networks; red triangles: open grooves. No error bars. Zero solute clash holds in 9 of 9 receptors against 0.65 to 1 (agrees).

![Extended Data Fig. 10](/home/ben/code/projects/free-energy/experiments/gci_regime_diagnostic/figures/receptor_enclosure_vs_archived_diagnostic.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/gci_regime_diagnostic/figures/receptor_enclosure_vs_archived_diagnostic.commentary.md -->

**Extended Data Fig. 11 | Stage-B GCI titration on EV-A71 2A ligand-bridging site HS005.** EV-A71 2A x7259a HS005 (4 Å sphere, 36 windows at 1.0 ns). Blue circles show tail-half mean occupancy; dotted line marks 0.1 waters. No error bars. Low-Adams occupancy is 0.742 waters against at most 0.1 waters (refuted).

![Extended Data Fig. 11](/home/ben/code/projects/free-energy/experiments/gci_regime_diagnostic/figures/paros_hs005_titration.png)
<!-- caption sidecar: /home/ben/code/projects/free-energy/experiments/gci_regime_diagnostic/figures/paros_hs005_titration.commentary.md -->

## Supplementary text

The file results/atoms.tsv of the gcmc_fep_paper_atoms experiment lists every atom with its upstream claim identifiers and digests. The file REFEREE_2026-12-01.md in this directory lists each defect found in the earlier drafts, the work each one needs, and the objection to the present title.

## Data and code availability

No public deposit exists yet, and the choice of repository is a decision of the project owner. The file results/tokens.tsv of this experiment names the source claims file of every printed number. The staged run records of each series are in the data directories of the experiments named in the Methods.

## References

- Adams (1974). Chemical potential of hard-sphere fluids by Monte Carlo methods. Molecular Physics. doi:10.1080/00268977400102551
- Adams (1975). Grand canonical ensemble Monte Carlo for a Lennard-Jones fluid. Molecular Physics. doi:10.1080/00268977500100221
- Amaro, \AAqvist, Bahar et al. (2025). The need to implement FAIR principles in biomolecular simulations. Nature Methods. doi:10.1038/s41592-025-02635-0
- Baumann, Horton, Henry et al. (2026). Large-scale collaborative assessment of binding free energy calculations for drug discovery using OpenFE. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.6c00089
- Bieniek, Cree, Pirie et al. (2022). An open-source molecular builder and free energy preparation workflow. Communications Chemistry. doi:10.1038/s42004-022-00754-9
- Bruce Macdonald, Cave-Ayland, Ross et al. (2018). Ligand-sensitive water networks: grand canonical Monte Carlo in alchemical free energy calculations. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.8b00614
- Clopper, Pearson (1934). The use of confidence or fiducial limits illustrated in the case of the binomial. Biometrika. doi:10.1093/biomet/26.4.404
- Darby, Hopkins, Shimizu et al. (2019). Water networks can determine the affinity of ligand binding to proteins. Journal of the American Chemical Society. doi:10.1021/jacs.9b06275
- Deng, Roux (2008). Computation of binding free energy with molecular dynamics and grand canonical Monte Carlo simulations. Journal of Chemical Physics. doi:10.1063/1.2842080
- Eastman, Swails, Chodera et al. (2017). OpenMM 7: rapid development of high performance algorithms for molecular dynamics. PLOS Computational Biology. doi:10.1371/journal.pcbi.1005659
- Ge, Wych, Samways et al. (2022). Enhancing sampling of water rehydration on ligand binding: a comparison of techniques. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.1c00590
- Grossfield, Patrone, Roe et al. (2019). Best practices for quantification of uncertainty and sampling quality in molecular simulations. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.1.1.5067
- Hahn, Bayly, Boby et al. (2022). Best practices for constructing, preparing, and evaluating protein-ligand binding affinity benchmarks. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.4.1.1497
- Hatch, Corti, Kofke et al. (2025). Best practices for developing Monte Carlo methodologies in molecular simulations. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.6.1.3289
- Hopkins, Le Grand, Walker et al. (2015). Long-time-step molecular dynamics through hydrogen mass repartitioning. Journal of Chemical Theory and Computation. doi:10.1021/ct5010406
- Hui, de Groot (2026). GrandFEP: grand canonical / water-swap MC combined with REST2 and terminal-flip MC for buried-water RBFE. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.6c00593
- Mey, Allen, Bruce Macdonald et al. (2020). Best practices for alchemical free energy calculations. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.2.1.18378
- Mölder, Jablonski, Letcher et al. (2021). Sustainable data analysis with Snakemake. F1000Research. doi:10.12688/f1000research.29032.2
- Olsson, S\ondergaard, Rostkowski et al. (2011). PROPKA3: consistent treatment of internal and surface residues in empirical pKa predictions. Journal of Chemical Theory and Computation. doi:10.1021/ct100578z
- Ross, Bodnarchuk, Essex (2015). Enhancing water sampling in free energy calculations with grand canonical Monte Carlo. Journal of the American Chemical Society. doi:10.1021/jacs.5b07940
- Ross, Bruce Macdonald, Cave-Ayland et al. (2017). Replica-exchange and standard state binding free energies with grand canonical Monte Carlo. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.7b00738
- Ross, Russell, Deng et al. (2020). Enhancing water sampling in free energy calculations with grand canonical Monte Carlo. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.0c00660
- Ross, Lu, Scarabelli et al. (2023). The maximal and current accuracy of rigorous protein-ligand binding free energy calculations. Communications Chemistry. doi:10.1038/s42004-023-01019-9
- Samways, Bruce Macdonald, Essex (2020). grand: a Python module for grand canonical water sampling in OpenMM. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.0c00648
- Shirts, Chodera (2008). Statistically optimal analysis of samples from multiple equilibrium states. Journal of Chemical Physics. doi:10.1063/1.2978177
- Wahl, Smie\vsko (2019). Assessing the predictive power of relative binding free energy calculations for test cases involving displacement of binding site water molecules. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.8b00826
- Wang, Wu, Deng et al. (2015). Accurate and reliable prediction of relative ligand binding potency in prospective drug discovery by way of a modern free-energy calculation protocol and force field. Journal of the American Chemical Society. doi:10.1021/ja512751q
- Woo, Dinner, Roux (2004). Grand canonical Monte Carlo simulations of water in protein environments. Journal of Chemical Physics. doi:10.1063/1.1784436
