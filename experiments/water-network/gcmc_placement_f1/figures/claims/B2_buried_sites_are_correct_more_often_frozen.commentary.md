# B2_buried_sites_are_correct_more_often_frozen

PREDICTION. GCMC sites with more receptor atoms around them match a deposited water more often (higher precision where buried), frozen run.

spearman r = +0.225, 95% CI [+0.082, +0.378] over 7 receptor(s), p = 0.028, R² = 0.051 (on ranks); claimed +0.20: AGREES. claimed 0.2 lies within the 95% CI [0.082, 0.378] for r = 0.225, resampling 7 receptor(s)

System gcmc_placement_f1; 112 rows, level reference; data bs_frozen: data/burial_sites_frozen.csv

The canvas: x axis bs_frozen.burial_4p5 (dimensionless), y axis bs_frozen.is_tp (dimensionless). 112 points from data/burial_sites_frozen.csv; one point is one row. 7 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in dimensionless. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
