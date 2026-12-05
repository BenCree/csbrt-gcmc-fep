# W12_thrombin_the_matched_accessible_control_does_not_recover_them_CONTROL

RANDOM CONTROL, the dated replacement for W3_thrombin and the harder test of the two. It differs from W3 in both ways that matter: the count is matched to the arm it is compared with (as many points as there are sites at occupancy >= 0.5, not as many as there are sites), and the points are drawn in the water-accessible volume, with no receptor heavy atom within 2.6 A, by placement.accessible_points.

fraction = 0, no interval; claimed range [0, 0.3]: UNVERIFIABLE. fewer than 3 independent units to resample over water, so no interval exists

System gcmc_ab_targets; 2 rows, level reference; data recovery_thrombin: data/water_recovery_thrombin.csv

The canvas: x axis recovery_thrombin.recovered_random_occ50 (1), y axis recovery_thrombin.recovered_random_occ50 (1). 2 points from data/water_recovery_thrombin.csv; one point is one row. 2 water(s), one colour per water, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn, and the result line above has no interval.
