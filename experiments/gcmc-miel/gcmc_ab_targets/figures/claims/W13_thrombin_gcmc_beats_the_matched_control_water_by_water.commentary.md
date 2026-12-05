# W13_thrombin_gcmc_beats_the_matched_control_water_by_water

THE PAIRED COMPARISON, which is the question W11 and W12 answer only separately: on the waters where the two arms disagree, does GCMC win? One value per deposited water, +1 where the occupied GCMC sites recover it and the typical accessible control draw does not, -1 where the reverse, 0 where they agree and the water is dropped as a tie and counted. The claim is that GCMC wins on more than half of the non-tied waters.

UNVERIFIABLE: no water is left to count: of 2 usable row(s), 2 are ties (exact zeros) and 0 water(s) split evenly, so n_units is 0 and the sign test has nothing to test

System gcmc_ab_targets; 2 rows, level reference; data recovery_thrombin: data/water_recovery_thrombin.csv

The canvas: x axis recovery_thrombin.gcmc_beats_random_occ50 (1), y axis recovery_thrombin.gcmc_beats_random_occ50 (1). 2 points from data/water_recovery_thrombin.csv; one point is one row. 2 water(s), one colour per water, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn, and the result line above has no interval.
