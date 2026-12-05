# W6_p38_the_sites_on_crystal_waters_are_the_occupied_ones

The other direction from W11, and the one a screening workflow needs: W11 asks whether the deposited waters were found, this asks whether occupancy tells you WHICH sites to keep.

topn_recovery = 0.1429, 95% CI [0.00361, 0.5787] over 7 site(s); claimed range [0.5, 1]: UNVERIFIABLE. the 95% Clopper-Pearson CI [0.00361, 0.5787] for the share of actives recovered = 0.1429 (1 of 7 actives are among the 6 shortlisted of 108 site(s), 0 dropped as missing; chance share 0.05556; exact hypergeometric P(at least 1) = 0.338, two-sided p = 0.675), 7 actives treated as independent trials (conservative when they compete for places), nothing resampled straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on

System gcmc_ab_targets; 108 rows, level reference; data sites_p38: data/gcmc_sites_p38.csv

The canvas: x axis sites_p38.near_crystal (1), y axis sites_p38.top_occupancy (1). 108 points from data/gcmc_sites_p38.csv; one point is one row. 108 site(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
