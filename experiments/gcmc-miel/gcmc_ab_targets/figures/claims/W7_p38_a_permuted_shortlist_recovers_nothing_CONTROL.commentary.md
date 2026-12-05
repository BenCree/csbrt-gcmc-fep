# W7_p38_a_permuted_shortlist_recovers_nothing_CONTROL

RANDOM CONTROL for W6, structurally matched: the same table, the same label, the same number of shortlist places, and the shortlist membership permuted over the sites with a declared seed. Its expected estimate is the chance share of shortlist places among all sites, which is 0.07 for a run with 9 shortlisted sites of 131, so a value near or above the method arm's would mean W6 is reporting how many sites are shortlisted rather than which. 0.3 as the upper bound is this experiment's own convention for a control range, set by W3 when the experiment was registered, and is not a new choice.

topn_recovery = 0.1429, 95% CI [0.00361, 0.5787] over 7 site(s); claimed range [0, 0.3]: UNVERIFIABLE. the 95% Clopper-Pearson CI [0.00361, 0.5787] for the share of actives recovered = 0.1429 (1 of 7 actives are among the 6 shortlisted of 108 site(s), 0 dropped as missing; chance share 0.05556; exact hypergeometric P(at least 1) = 0.338, two-sided p = 0.675), 7 actives treated as independent trials (conservative when they compete for places), nothing resampled straddles a bound of the claimed range [0, 0.3]; the data cannot tell which side the value is on

System gcmc_ab_targets; 108 rows, level reference; data sites_p38: data/gcmc_sites_p38.csv

The canvas: x axis sites_p38.near_crystal (1), y axis sites_p38.top_occupancy_permuted (1). 108 points from data/gcmc_sites_p38.csv; one point is one row. 108 site(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
