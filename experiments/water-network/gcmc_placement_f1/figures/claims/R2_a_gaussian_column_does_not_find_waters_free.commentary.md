# R2_a_gaussian_column_does_not_find_waters_free

RANDOM CONTROL, dimension-matched: one seeded Gaussian per deposited water against found_gcmc.

spearman r = -0.033, 95% CI [-0.333, +0.241] over 14 receptor(s), p = 0.78, R² = 0.001 (on ranks); claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [-0.333, 0.241] for r = -0.033, resampling 14 receptor(s)

System gcmc_placement_f1; 77 rows, level reference; data bw_free: data/burial_waters_free.csv

The canvas: x axis bw_free.random_u (dimensionless), y axis bw_free.found_gcmc (dimensionless). 77 points from data/burial_waters_free.csv; one point is one row. 14 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in dimensionless. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
