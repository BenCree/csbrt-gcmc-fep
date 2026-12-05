# C2_five_of_51_edges_move_more_than_2_kcal

FEP_SCATTER_DIAGNOSIS.md line 34: "Five edges move by more than 2 kcal/mol between replicates of an identical protocol". Claimed as the share 5 / 51 = 0.098039..., because binomial_count estimates k / n.

binomial_count = 0.09804, 95% CI [0.03261, 0.2141] over 51 edge(s); claimed 0.09804: AGREES. claimed 0.09803921568627451 lies within the exact 95% Clopper-Pearson CI [0.03261, 0.2141] for the share = 0.09804 (5 of 51 edge(s) pass, 0 dropped as missing; exact two-sided binomial p = 2.33e-09 against 0.5), 51 independent edge(s), nothing resampled

System gcmc_fep_scatter; 51 rows, level real; data edges: data/edges.csv

The canvas: x axis edges.range_above_2 (1), y axis edges.range_above_2 (1). 51 points from data/edges.csv; one point is one row. 51 edge(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed at 0.0980392; estimate at 0.098039. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
