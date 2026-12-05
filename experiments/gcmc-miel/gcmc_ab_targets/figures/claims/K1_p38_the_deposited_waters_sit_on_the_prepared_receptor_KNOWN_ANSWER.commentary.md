# K1_p38_the_deposited_waters_sit_on_the_prepared_receptor_KNOWN_ANSWER

KNOWN ANSWER, and it must come back 1. Every recovery claim for p38 compares coordinates from two files: the deposited waters in the PLBenchmark source PDB and the sites of a simulation built from funnel_pilot's prepared receptor.

fraction = 1, 95% CI [1, 1] over 3 water(s); claimed range [0.9, 1]: AGREES. the 95% CI [1, 1] for fraction = 1, resampling 3 water(s) lies within the claimed range [0.9, 1]

System gcmc_ab_targets; 3 rows, level reference; data recovery_p38: data/water_recovery_p38.csv

The canvas: x axis recovery_p38.on_receptor (1), y axis recovery_p38.on_receptor (1). 3 points from data/water_recovery_p38.csv; one point is one row. 3 water(s), one colour per water, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
