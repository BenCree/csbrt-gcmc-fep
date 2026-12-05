# W1_more_water_near_the_ligand_goes_with_tighter_binding_within_target

THE QUESTION, with ligand size held fixed and pooled over targets only AFTER the residual is formed within each one. PREDICTION [agrees, 45 percent]: a weak positive.

spearman r = -0.025, 95% CI [-0.064, +0.016] over 801 uniprot(s), p = 0.001, R² = 0.001 (on ranks); claimed n/a: REFUTED. the 95% CI [-0.064, 0.016] for r = -0.025, resampling 801 uniprot(s) lies OUTSIDE the claimed range [0.05, 1]

System water_count_vs_affinity; 21346 rows, level reference; data residuals: data/residuals.csv

The canvas: x axis residuals.water_resid (rank), y axis residuals.affinity_resid (rank). 21346 points from data/residuals.csv; one point is one row. 801 uniprot(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in rank. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
