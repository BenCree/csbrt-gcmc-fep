# B1_buried_waters_are_found_more_often_frozen

PREDICTION. Deposited waters with more receptor atoms around them are more often found by GCMC, frozen run: a buried water sits in a pocket the grand-canonical move set fills reliably, and burial predicts residence in MD (gcmc_md_water M2, +0.541).

spearman r = +0.600, 95% CI [+0.353, +0.842] over 7 receptor(s), p < 0.0005, R² = 0.360 (on ranks); claimed +0.20: REFUTED. claimed 0.2 lies OUTSIDE the 95% CI [0.353, 0.842] for r = 0.600, resampling 7 receptor(s)

System gcmc_placement_f1; 34 rows, level reference; data bw_frozen: data/burial_waters_frozen.csv

The canvas: x axis bw_frozen.burial_4p5 (dimensionless), y axis bw_frozen.found_gcmc (dimensionless). 34 points from data/burial_waters_frozen.csv; one point is one row. 7 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in dimensionless. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
