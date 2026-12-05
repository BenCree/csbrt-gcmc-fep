# W17_thrombin_the_uniform_count_matched_control_exact_interval_CONTROL

RANDOM CONTROL, the dated exact replacement for W3_thrombin, registered 2026-11-13. It reads the same column W3 reads and changes only the estimator, from `fraction` to `binomial_count`.

binomial_count = 0, 95% CI [0, 0.8419] over 2 water(s); claimed range [0, 0.3]: UNVERIFIABLE. the exact 95% Clopper-Pearson CI [0, 0.8419] for the share = 0 (0 of 2 water(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.5 against 0.5), 2 independent water(s), nothing resampled straddles a bound of the claimed range [0, 0.3]; the data cannot tell which side the value is on

System gcmc_ab_targets; 2 rows, level reference; data recovery_thrombin: data/water_recovery_thrombin.csv

The canvas: x axis recovery_thrombin.recovered_random (1), y axis recovery_thrombin.recovered_random (1). 2 points from data/water_recovery_thrombin.csv; one point is one row. 2 water(s), one colour per water, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
