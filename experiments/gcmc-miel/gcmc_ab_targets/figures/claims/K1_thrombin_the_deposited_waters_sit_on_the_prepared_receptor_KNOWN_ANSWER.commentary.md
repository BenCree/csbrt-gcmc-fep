# K1_thrombin_the_deposited_waters_sit_on_the_prepared_receptor_KNOWN_ANSWER

KNOWN ANSWER, and it must come back 1. Every recovery claim for thrombin compares coordinates from two files: the deposited waters in the PLBenchmark source PDB and the sites of a simulation built from funnel_pilot's prepared receptor.

fraction = 1, no interval; claimed range [0.9, 1]: UNVERIFIABLE. fewer than 3 independent units to resample over water, so no interval exists

System gcmc_ab_targets; 2 rows, level reference; data recovery_thrombin: data/water_recovery_thrombin.csv

The canvas: x axis recovery_thrombin.on_receptor (1), y axis recovery_thrombin.on_receptor (1). 2 points from data/water_recovery_thrombin.csv; one point is one row. 2 water(s), one colour per water, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn, and the result line above has no interval.
