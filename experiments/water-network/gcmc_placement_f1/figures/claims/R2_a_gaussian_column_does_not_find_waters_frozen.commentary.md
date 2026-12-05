# R2_a_gaussian_column_does_not_find_waters_frozen

RANDOM CONTROL, dimension-matched: one seeded Gaussian per deposited water against found_gcmc.

spearman r = -0.255, 95% CI [-0.562, +0.304] over 7 receptor(s), p = 0.13, R² = 0.065 (on ranks); claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [-0.562, 0.304] for r = -0.255, resampling 7 receptor(s)

System gcmc_placement_f1; 34 rows, level reference; data bw_frozen: data/burial_waters_frozen.csv

The canvas: x axis bw_frozen.random_u (dimensionless), y axis bw_frozen.found_gcmc (dimensionless). 34 points from data/burial_waters_frozen.csv; one point is one row. 7 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in dimensionless. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
