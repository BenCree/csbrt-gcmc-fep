# W17_p38_the_uniform_count_matched_control_exact_interval_CONTROL

RANDOM CONTROL, the dated exact replacement for W3_p38, registered 2026-11-13. It reads the same column W3 reads and changes only the estimator, from `fraction` to `binomial_count`.

binomial_count = 1, 95% CI [0.2924, 1] over 3 water(s); claimed range [0, 0.3]: UNVERIFIABLE. the exact 95% Clopper-Pearson CI [0.2924, 1] for the share = 1 (3 of 3 water(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.25 against 0.5), 3 independent water(s), nothing resampled straddles a bound of the claimed range [0, 0.3]; the data cannot tell which side the value is on

System gcmc_ab_targets; 3 rows, level reference; data recovery_p38: data/water_recovery_p38.csv

The canvas: x axis recovery_p38.recovered_random (1), y axis recovery_p38.recovered_random (1). 3 points from data/water_recovery_p38.csv; one point is one row. 3 water(s), one colour per water, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
