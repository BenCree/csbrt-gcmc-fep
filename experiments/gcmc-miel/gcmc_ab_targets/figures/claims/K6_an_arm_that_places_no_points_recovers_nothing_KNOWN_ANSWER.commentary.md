# K6_an_arm_that_places_no_points_recovers_nothing_KNOWN_ANSWER

KNOWN ANSWER and the failing twin of W18. The table carries a fourth arm that places no points at all, and its control rate must be exactly 0 on every target: an empty point set recovers nothing.

mean = 0, 95% CI [0, 0] over 3 target(s); claimed range [0, 0]: AGREES. the 95% CI [0, 0] for mean = 0, resampling 3 target(s) lies within the claimed range [0, 0]

System gcmc_ab_targets; 3 rows, level test_case; data controls_zero: data/control_rate_zero_points.csv

The canvas: x axis controls_zero.control_rate_mean (1), y axis controls_zero.control_rate_mean (1). 3 points from data/control_rate_zero_points.csv; one point is one row. 3 target(s), one colour per target, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
