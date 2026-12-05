# W8_tyk2_crystal_water_recovery_exact_interval

The same quantity as W2_tyk2, which is registered as a `fraction`, with the exact Clopper-Pearson interval in its place. Registered 2026-11-13 and labelled a replacement, because a bootstrap over ten units collapses to [1, 1] at 10 of 10 and reports certainty the data do not carry, while the exact interval at 10 of 10 is [0.692, 1].

binomial_count = 1, 95% CI [0.025, 1] over 1 water(s); claimed range [0.5, 1]: UNVERIFIABLE. the exact 95% Clopper-Pearson CI [0.025, 1] for the share = 1 (1 of 1 water(s) pass, 0 dropped as missing; exact two-sided binomial p = 1 against 0.5), 1 independent water(s), nothing resampled straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on

System gcmc_ab_targets; 1 rows, level reference; data recovery_tyk2: data/water_recovery_tyk2.csv

The canvas: x axis recovery_tyk2.recovered (1), y axis recovery_tyk2.recovered (1). 1 points from data/water_recovery_tyk2.csv; one point is one row. 1 water(s), all points one colour, because more than 20 colours cannot be read. No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
