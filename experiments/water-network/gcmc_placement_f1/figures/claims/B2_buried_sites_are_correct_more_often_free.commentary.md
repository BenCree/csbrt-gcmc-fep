# B2_buried_sites_are_correct_more_often_free

PREDICTION. GCMC sites with more receptor atoms around them match a deposited water more often (higher precision where buried), free run.

spearman r = +0.010, 95% CI [-0.107, +0.144] over 14 receptor(s), p = 0.91, R² = 0.000 (on ranks); claimed +0.20: REFUTED. claimed 0.2 lies OUTSIDE the 95% CI [-0.107, 0.144] for r = 0.010, resampling 14 receptor(s)

System gcmc_placement_f1; 126 rows, level reference; data bs_free: data/burial_sites_free.csv

The canvas: x axis bs_free.burial_4p5 (dimensionless), y axis bs_free.is_tp (dimensionless). 126 points from data/burial_sites_free.csv; one point is one row. 14 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in dimensionless. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
