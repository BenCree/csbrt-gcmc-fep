# W13_p38_gcmc_beats_the_matched_control_water_by_water

THE PAIRED COMPARISON, which is the question W11 and W12 answer only separately: on the waters where the two arms disagree, does GCMC win? One value per deposited water, +1 where the occupied GCMC sites recover it and the typical accessible control draw does not, -1 where the reverse, 0 where they agree and the water is dropped as a tie and counted. The claim is that GCMC wins on more than half of the non-tied waters.

sign_test = 1, no interval; claimed range [0.5, 1]: UNVERIFIABLE. fewer than 3 independent units to resample over water, so no interval exists

System gcmc_ab_targets; 3 rows, level reference; data recovery_p38: data/water_recovery_p38.csv

The canvas: x axis recovery_p38.gcmc_beats_random_occ50 (1), y axis recovery_p38.gcmc_beats_random_occ50 (1). 3 points from data/water_recovery_p38.csv; one point is one row. 3 water(s), one colour per water, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn, and the result line above has no interval.
