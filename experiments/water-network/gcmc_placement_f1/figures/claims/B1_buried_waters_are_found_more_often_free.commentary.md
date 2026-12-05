# B1_buried_waters_are_found_more_often_free

PREDICTION. Deposited waters with more receptor atoms around them are more often found by GCMC, free run: a buried water sits in a pocket the grand-canonical move set fills reliably, and burial predicts residence in MD (gcmc_md_water M2, +0.541).

spearman r = +0.377, 95% CI [+0.154, +0.560] over 14 receptor(s), p = 0.0035, R² = 0.142 (on ranks); claimed +0.20: AGREES. claimed 0.2 lies within the 95% CI [0.154, 0.560] for r = 0.377, resampling 14 receptor(s)

System gcmc_placement_f1; 77 rows, level reference; data bw_free: data/burial_waters_free.csv

The canvas: x axis bw_free.burial_4p5 (dimensionless), y axis bw_free.found_gcmc (dimensionless). 77 points from data/burial_waters_free.csv; one point is one row. 14 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in dimensionless. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
