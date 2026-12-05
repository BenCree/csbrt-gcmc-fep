# W15_p38_the_matched_accessible_control_rate_CONTROL

RANDOM CONTROL, the dated replacement for W12_p38, registered 2026-11-13 after the first run of the analysis showed that W12's column is 0 by construction and before this quantity was read. It adjudicates the control's RATE rather than a threshold on it: p_random_recovered is, for each deposited water, the share of the 200 seeded accessible draws in which some control point lands within 1.5 A of it, and this claim is its mean over the waters of p38.

mean = 0.08667, 95% CI [0.075, 0.095] over 3 water(s); claimed range [0, 0.3]: AGREES. the 95% CI [0.075, 0.095] for mean = 0.08667, resampling 3 water(s) lies within the claimed range [0, 0.3]

System gcmc_ab_targets; 3 rows, level reference; data recovery_p38: data/water_recovery_p38.csv

The canvas: x axis recovery_p38.p_random_recovered (1), y axis recovery_p38.p_random_recovered (1). 3 points from data/water_recovery_p38.csv; one point is one row. 3 water(s), one colour per water, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
