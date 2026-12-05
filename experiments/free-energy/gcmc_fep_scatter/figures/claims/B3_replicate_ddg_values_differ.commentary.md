# B3_replicate_ddg_values_differ

The second half of the twin, on the number rather than the bytes: bit-identical ddG across replicates would mean no independent sampling. Expected 51 of 51.

binomial_count = 1, 95% CI [0.9302, 1] over 51 edge(s); claimed range [0.9, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.9302, 1] for the share = 1 (51 of 51 edge(s) pass, 0 dropped as missing; exact two-sided binomial p = 8.88e-16 against 0.5), 51 independent edge(s), nothing resampled lies within the claimed range [0.9, 1]

System gcmc_fep_scatter; 51 rows, level real; data edges: data/edges.csv

The canvas: x axis edges.ddg_differs (1), y axis edges.ddg_differs (1). 51 points from data/edges.csv; one point is one row. 51 edge(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.9; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
