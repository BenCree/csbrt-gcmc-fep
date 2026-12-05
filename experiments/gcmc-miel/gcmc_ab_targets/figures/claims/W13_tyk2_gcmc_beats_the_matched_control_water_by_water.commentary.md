# W13_tyk2_gcmc_beats_the_matched_control_water_by_water

THE PAIRED COMPARISON, which is the question W11 and W12 answer only separately: on the waters where the two arms disagree, does GCMC win? One value per deposited water, +1 where the occupied GCMC sites recover it and the typical accessible control draw does not, -1 where the reverse, 0 where they agree and the water is dropped as a tie and counted. The claim is that GCMC wins on more than half of the non-tied waters.

UNVERIFIABLE: no water is left to count: of 1 usable row(s), 1 are ties (exact zeros) and 0 water(s) split evenly, so n_units is 0 and the sign test has nothing to test

System gcmc_ab_targets; 1 rows, level reference; data recovery_tyk2: data/water_recovery_tyk2.csv

The canvas: x axis recovery_tyk2.gcmc_beats_random_occ50 (1), y axis recovery_tyk2.gcmc_beats_random_occ50 (1). 1 points from data/water_recovery_tyk2.csv; one point is one row. 1 water(s), all points one colour, because more than 20 colours cannot be read. No reference line is drawn. No error bars are drawn, and the result line above has no interval.
