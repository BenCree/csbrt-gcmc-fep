# O3_POSTHOC_rex_failed_free_leg_edges_lose_their_estimate

POST HOC, formed after the read-only grep described in the header showed the rex failure list and the rex missing-analysis list to be the same six edges. Stated so the second way a failed free leg can corrupt a result, by removing the edge rather than widening it, is adjudicated and not asserted. 6 of 6 agrees at [0.541, 1.0]; registered knowing the count.

binomial_count = 1, 95% CI [0.5407, 1] over 6 edge(s); claimed range [0.5, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.5407, 1] for the share = 1 (6 of 6 edge(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.0312 against 0.5), 6 independent edge(s), nothing resampled lies within the claimed range [0.5, 1]

System ev71_outlier_edge_diagnostic; 6 rows, level reference; data s2_failed: data/s2_failed_edges.csv

The canvas: x axis s2_failed.estimate_lost (1), y axis s2_failed.estimate_lost (1). 6 points from data/s2_failed_edges.csv; one point is one row. 6 edge(s), one colour per edge, each named in the key (matplotlib tab20). The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
