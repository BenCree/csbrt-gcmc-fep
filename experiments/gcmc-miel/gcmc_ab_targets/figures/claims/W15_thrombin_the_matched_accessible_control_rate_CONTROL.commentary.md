# W15_thrombin_the_matched_accessible_control_rate_CONTROL

RANDOM CONTROL, the dated replacement for W12_thrombin, registered 2026-11-13 after the first run of the analysis showed that W12's column is 0 by construction and before this quantity was read. It adjudicates the control's RATE rather than a threshold on it: p_random_recovered is, for each deposited water, the share of the 200 seeded accessible draws in which some control point lands within 1.5 A of it, and this claim is its mean over the waters of thrombin.

mean = 0.115, no interval; claimed range [0, 0.3]: UNVERIFIABLE. fewer than 3 independent units to resample over water, so no interval exists

System gcmc_ab_targets; 2 rows, level reference; data recovery_thrombin: data/water_recovery_thrombin.csv

The canvas: x axis recovery_thrombin.p_random_recovered (1), y axis recovery_thrombin.p_random_recovered (1). 2 points from data/water_recovery_thrombin.csv; one point is one row. 2 water(s), one colour per water, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn, and the result line above has no interval.
