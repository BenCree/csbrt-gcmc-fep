# STAGE_CHI2_COMPLETENESS_KNOWN_ANSWER

KNOWN ANSWER: flipped-chi2 basin staging completeness (252/252 CRY1+CRY2 clusters on 6KX7/6KX8, k=6 packed, 0.8 ns SPO, unique seeds 440000..440251).

binomial_count = 1, 95% CI [0.9855, 1] over 252 cluster_id(s); claimed range [0.95, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.9855, 1] for the share = 1 (252 of 252 cluster_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 2.76e-76 against 0.5), 252 independent cluster_id(s), nothing resampled lies within the claimed range [0.95, 1]

System cry1_cry2_trp399_ensemble_bedroc_rescue; 252 rows, level reference; data basin_chi2: data/basin_chi2_252.csv

The canvas: x axis basin_chi2.staged_ok (boolean), y axis basin_chi2.staged_ok (boolean). 252 points from data/basin_chi2_252.csv; one point is one row. 252 cluster_id(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the cluster_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.95; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
