# O2_outlier_edges_are_failed_free_leg_edges

PREDICTION, the hypothesis in its direct form: the five edges with replicate range above 2 kcal/mol are edges whose free leg failed to minimise in at least one replicate, so at least 4 of 5 carry a failure. At n = 5 this can refute (0 or 1 of 5) and can never agree; counted above.

binomial_count = 0, 95% CI [0, 0.5218] over 5 edge(s); claimed range [0.8, 1]: REFUTED. the exact 95% Clopper-Pearson CI [0, 0.5218] for the share = 0 (0 of 5 edge(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.0625 against 0.5), 5 independent edge(s), nothing resampled lies OUTSIDE the claimed range [0.8, 1]

System ev71_outlier_edge_diagnostic; 5 rows, level reference; data s1_outliers: data/s1_outliers.csv

The canvas: x axis s1_outliers.free_fail_any (1), y axis s1_outliers.free_fail_any (1). 5 points from data/s1_outliers.csv; one point is one row. 5 edge(s), one colour per edge, each named in the key (matplotlib tab20). The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.8; claimed upper bound at 1; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
