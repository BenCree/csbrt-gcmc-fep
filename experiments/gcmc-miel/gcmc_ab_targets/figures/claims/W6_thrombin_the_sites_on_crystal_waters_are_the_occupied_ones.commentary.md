# W6_thrombin_the_sites_on_crystal_waters_are_the_occupied_ones

The other direction from W11, and the one a screening workflow needs: W11 asks whether the deposited waters were found, this asks whether occupancy tells you WHICH sites to keep.

topn_recovery = 0, 95% CI [0, 0.6024] over 4 site(s); claimed range [0.5, 1]: UNVERIFIABLE. the 95% Clopper-Pearson CI [0, 0.6024] for the share of actives recovered = 0 (0 of 4 actives are among the 9 shortlisted of 131 site(s), 0 dropped as missing; chance share 0.0687; exact hypergeometric P(at least 0) = 1, two-sided p = 1), 4 actives treated as independent trials (conservative when they compete for places), nothing resampled straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on

System gcmc_ab_targets; 131 rows, level reference; data sites_thrombin: data/gcmc_sites_thrombin.csv

The canvas: x axis sites_thrombin.near_crystal (1), y axis sites_thrombin.top_occupancy (1). 131 points from data/gcmc_sites_thrombin.csv; one point is one row. 131 site(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
