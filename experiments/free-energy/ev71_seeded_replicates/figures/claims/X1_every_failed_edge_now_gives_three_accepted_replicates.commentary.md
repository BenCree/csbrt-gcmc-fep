# X1_every_failed_edge_now_gives_three_accepted_replicates

PREDICTION, the owner's request ('make them do'). Every edge that failed in S1, S2 or S5 gives three accepted seeded replicates: bound and free legs, GCMC read back false, recorded seeds read back, distinct frames.

binomial_count = 1, 95% CI [0.6637, 1] over 9 edge_id(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6637, 1] for the share = 1 (9 of 9 edge_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00391 against 0.5), 9 independent edge_id(s), nothing resampled lies within the claimed range [0.6, 1]

System ev71_seeded_replicates; 9 rows, level real; data rerun_results: data/rerun_results.csv

The canvas: x axis rerun_results.all_three_accepted (1), y axis rerun_results.all_three_accepted (1). 9 points from data/rerun_results.csv; one point is one row. 9 edge_id(s), one colour per edge_id, each named in the key (matplotlib tab20). The value is spread over the edge_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
