# W12_p38_the_matched_accessible_control_does_not_recover_them_CONTROL

RANDOM CONTROL, the dated replacement for W3_p38 and the harder test of the two. It differs from W3 in both ways that matter: the count is matched to the arm it is compared with (as many points as there are sites at occupancy >= 0.5, not as many as there are sites), and the points are drawn in the water-accessible volume, with no receptor heavy atom within 2.6 A, by placement.accessible_points.

fraction = 0, 95% CI [0, 0] over 3 water(s); claimed range [0, 0.3]: AGREES. the 95% CI [0, 0] for fraction = 0, resampling 3 water(s) lies within the claimed range [0, 0.3]

System gcmc_ab_targets; 3 rows, level reference; data recovery_p38: data/water_recovery_p38.csv

The canvas: x axis recovery_p38.recovered_random_occ50 (1), y axis recovery_p38.recovered_random_occ50 (1). 3 points from data/water_recovery_p38.csv; one point is one row. 3 water(s), one colour per water, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
