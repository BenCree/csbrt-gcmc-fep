# gcmc_md_classification lab book

## 2026-10-21, registration (before any confusion matrix was computed)

1. **Question.** Treated as a classifier, does a high GCMC site occupancy predict that plain MD keeps a water on the site (F1 and MCC from TP, FP, FN, TN)? F1 at or below the permutation null confirms the earlier null of gcmc_md_water M1 (Spearman -0.014 [-0.140, +0.119], 15 receptors).
2. **Data.** `/home/ben/code/projects/water-network/gcmc-miel/gcmc_md_water/data/md_sites.csv` (1,630 rows, 15 receptors; rows of kind `site` carry `gcmc_occupancy` and `md_occupancy`). Unit: the receptor.
3. **Method.** Universe: GCMC sites at occupancy >= 0.2. Predicted positive: GCMC occupancy >= 0.5. Truth: md_occupancy >= 0.5. TP, FP, FN, TN, precision, recall, F1, MCC, accuracy. Choices that could have gone differently: the 0.5 truth cut-off (inherited rung); the candidate universe (recall is bounded by it).
4. **Controls.** Random: 2,000 seeded permutations of MD labels within a receptor. Standard: predict every site positive (F1 = 2p/(1+p)). Known answers: MD labels as predictions give F1 = 1; the four cells sum to the site count. Degenerate: a constant column returns unverifiable.
5. **Units.** Sites per receptor; F1, MCC dimensionless; one number is one receptor's score; sign tests over receptors, one mean (MCC) with its receptor bootstrap interval.
6. **Cost.** CPU seconds.

**Seen before registering:** gcmc_md_water M1 (-0.014 [-0.140, +0.119]). The claims P1 to P3 are not blind.

**Registration receipt.** `context.toml` sha256 `69a7dbbabdfe87403e84705d39bf8b135fa3599a5cd74a9f6d3ff88ab86b0e73` (6 claims), before the script, tests or any data file existed.

## 2026-10-21, result (CPU, seconds; `snakemake -c2`; 6 claims: 4 agree, 2 unverifiable, 0 refuted)

Per `results/claims.json` and `data/classification.csv` (15 receptors, 1,630 candidate sites). In **6 of 15 receptors no site reaches MD occupancy 0.5** (10GS, 2OBF, 2P4Y, 2VW5, 3PE2, 4GID): TP = 0, F1 = 0 and the permutation null is 0, a tie, so they drop out of the sign tests (n = 9). In the **9 receptors with MD-occupied sites**, GCMC F1 exceeds the permutation null in 8 of 9 (0.889 [0.667, 1.0], P1 agrees; 3GNW is the exception) and precision exceeds the base rate in 8 of 9 (P3 agrees). Mean MCC +0.174 [0.079, 0.280] (P2 unverifiable: the interval straddles the registered 0.1). Examples (TP/FP/FN, F1): 2CET 8/10/1 0.59; 2VOT 7/10/1 0.56; 2FVD 4/2/11 0.38; 3GNW 0/9/5 0.00.

How to read it. It does not contradict gcmc_md_water M1 (Spearman -0.014 [-0.140, +0.119]): M1 correlates GCMC occupancy with MD occupancy over all sites, where most MD occupancies are low; at the 0.5 rung, the sites GCMC rates highly are enriched for the few that MD keeps. Recall is bounded by the candidate universe (GCMC occupancy >= 0.2), so the false negatives are optimistic. The claims were not blind (M1 seen); the registered hypothesis was supported, not the expected refutation.
