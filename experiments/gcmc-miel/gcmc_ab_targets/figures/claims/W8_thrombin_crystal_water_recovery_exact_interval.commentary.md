# W8_thrombin_crystal_water_recovery_exact_interval

The same quantity as W2_thrombin, which is registered as a `fraction`, with the exact Clopper-Pearson interval in its place. Registered 2026-11-13 and labelled a replacement, because a bootstrap over ten units collapses to [1, 1] at 10 of 10 and reports certainty the data do not carry, while the exact interval at 10 of 10 is [0.692, 1].

binomial_count = 1, 95% CI [0.1581, 1] over 2 water(s); claimed range [0.5, 1]: UNVERIFIABLE. the exact 95% Clopper-Pearson CI [0.1581, 1] for the share = 1 (2 of 2 water(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.5 against 0.5), 2 independent water(s), nothing resampled straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on

System gcmc_ab_targets; 2 rows, level reference; data recovery_thrombin: data/water_recovery_thrombin.csv

The canvas: x axis recovery_thrombin.recovered (1), y axis recovery_thrombin.recovered (1). 2 points from data/water_recovery_thrombin.csv; one point is one row. 2 water(s), one colour per water, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
