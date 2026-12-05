# W11_p38_the_occupied_sites_recover_the_crystal_waters

THE DATED REPLACEMENT FOR W2_p38, registered 2026-11-13 before any recovery number existed. A deposited water is recovered when a GCMC site of occupancy >= 0.5 lies within 1.5 A of it.

binomial_count = 0.3333, 95% CI [0.008404, 0.9057] over 3 water(s); claimed range [0.5, 1]: UNVERIFIABLE. the exact 95% Clopper-Pearson CI [0.008404, 0.9057] for the share = 0.3333 (1 of 3 water(s) pass, 0 dropped as missing; exact two-sided binomial p = 1 against 0.5), 3 independent water(s), nothing resampled straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on

System gcmc_ab_targets; 3 rows, level reference; data recovery_p38: data/water_recovery_p38.csv

The canvas: x axis recovery_p38.recovered_occ50 (1), y axis recovery_p38.recovered_occ50 (1). 3 points from data/water_recovery_p38.csv; one point is one row. 3 water(s), one colour per water, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
