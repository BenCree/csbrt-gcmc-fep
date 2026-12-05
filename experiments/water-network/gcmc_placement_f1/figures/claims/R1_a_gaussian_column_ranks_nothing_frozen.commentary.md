# R1_a_gaussian_column_ranks_nothing_frozen

RANDOM CONTROL, dimension-matched: one seeded Gaussian per receptor against the GCMC F1. If it ranks, the design is leaking structure into row order.

spearman r = -0.559, 95% CI [-1.000, +0.427] over 7 receptor(s), p = 0.2, R² = 0.312 (on ranks); claimed +0.00: UNVERIFIABLE. claimed 0.0 lies within the 95% CI [-1.000, 0.427] for r = -0.559, resampling 7 receptor(s) — but that interval is 1.427 wide, over the 1.0 at which it stops discriminating. The data cannot tell, which is not the same as the claim holding

System gcmc_placement_f1; 7 rows, level reference; data f1_frozen: data/f1_frozen.csv

The canvas: x axis f1_frozen.random_u (dimensionless), y axis f1_frozen.f1_gcmc (dimensionless). 7 points from data/f1_frozen.csv; one point is one row. 7 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in dimensionless. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
