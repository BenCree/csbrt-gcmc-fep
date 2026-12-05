# P3_gcmc_f1_is_below_half_free

PREDICTION, absolute level. The mean GCMC F1 over receptors is at most 0.5, free run: recall at the 0.5 rung was 0.375 and 0.75 on the first two receptors and many sites sit in the ligand volume, so precision should be low.

mean = 0.2442, 95% CI [0.1548, 0.3308] over 14 receptor(s); claimed range [0, 0.5]: AGREES. the 95% CI [0.1548, 0.3308] for mean = 0.2442, resampling 14 receptor(s) lies within the claimed range [0, 0.5]

System gcmc_placement_f1; 14 rows, level reference; data f1_free: data/f1_free.csv

The canvas: x axis f1_free.f1_gcmc (dimensionless), y axis f1_free.f1_gcmc (dimensionless). 14 points from data/f1_free.csv; one point is one row. 14 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
