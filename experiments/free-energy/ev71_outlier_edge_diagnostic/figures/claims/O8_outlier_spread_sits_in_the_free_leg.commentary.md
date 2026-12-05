# O8_outlier_spread_sits_in_the_free_leg

PREDICTION, the mechanism: if a misplaced free-leg ligand made an edge an outlier, the replicate spread of that edge sits in the free leg, so the free-leg dG range exceeds the bound-leg dG range on at least 4 of the 5 outliers. Refutes at 0 or 1 of 5, never agrees.

binomial_count = 0.6, 95% CI [0.1466, 0.9473] over 5 edge(s); claimed range [0.8, 1]: UNVERIFIABLE. the exact 95% Clopper-Pearson CI [0.1466, 0.9473] for the share = 0.6 (3 of 5 edge(s) pass, 0 dropped as missing; exact two-sided binomial p = 1 against 0.5), 5 independent edge(s), nothing resampled straddles a bound of the claimed range [0.8, 1]; the data cannot tell which side the value is on

System ev71_outlier_edge_diagnostic; 5 rows, level reference; data s1_outliers: data/s1_outliers.csv

The canvas: x axis s1_outliers.free_leg_spread_dominates (1), y axis s1_outliers.free_leg_spread_dominates (1). 5 points from data/s1_outliers.csv; one point is one row. 5 edge(s), one colour per edge, each named in the key (matplotlib tab20). The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.8; claimed upper bound at 1; estimate at 0.6. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
