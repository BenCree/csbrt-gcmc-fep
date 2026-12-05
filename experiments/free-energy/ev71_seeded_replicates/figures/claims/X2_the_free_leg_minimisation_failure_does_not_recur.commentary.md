# X2_the_free_leg_minimisation_failure_does_not_recur

PREDICTION, the root-cause claim. Eight of the nine edges failed in S1 or S2 through free-leg minimisation under prepare_fep.py 3195ef9b or f3b1e696.

binomial_count = 1, 95% CI [0.6637, 1] over 9 edge_id(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6637, 1] for the share = 1 (9 of 9 edge_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00391 against 0.5), 9 independent edge_id(s), nothing resampled lies within the claimed range [0.6, 1]

System ev71_seeded_replicates; 9 rows, level real; data rerun_results: data/rerun_results.csv

The canvas: x axis rerun_results.free_leg_clean (1), y axis rerun_results.free_leg_clean (1). 9 points from data/rerun_results.csv; one point is one row. 9 edge_id(s), one colour per edge_id, each named in the key (matplotlib tab20). The value is spread over the edge_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
