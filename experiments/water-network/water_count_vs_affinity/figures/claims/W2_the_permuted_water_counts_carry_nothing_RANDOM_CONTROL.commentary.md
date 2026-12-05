# W2_the_permuted_water_counts_carry_nothing_RANDOM_CONTROL

THE RANDOM CONTROL. Water counts permuted WITHIN target, so each target keeps its own count distribution, its ligand count and its missing pattern, and only the pairing of count to ligand changes.

spearman r = -0.000, 95% CI [-0.016, +0.015] over 801 uniprot(s), p = 0.95, R² = 0.000 (on ranks); claimed n/a: AGREES. the 95% CI [-0.016, 0.015] for r = -0.000, resampling 801 uniprot(s) lies within the claimed range [-0.05, 0.05]

System water_count_vs_affinity; 21346 rows, level reference; data residuals: data/residuals.csv

The canvas: x axis residuals.water_resid_permuted (rank), y axis residuals.affinity_resid (rank). 21346 points from data/residuals.csv; one point is one row. 801 uniprot(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in rank. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
