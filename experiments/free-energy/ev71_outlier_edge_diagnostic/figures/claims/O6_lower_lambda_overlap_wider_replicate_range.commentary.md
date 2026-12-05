# O6_lower_lambda_overlap_wider_replicate_range

PREDICTION: an edge whose worst adjacent-window overlap is small is a poorly connected lambda schedule and should reproduce worse, so the minimum overlap correlates negatively with the replicate range. A recorded alternative explanation of the outliers, independent of the failure logs.

spearman r = -0.388, 95% CI [-0.593, -0.132] over 51 edge(s), p = 0.005, R² = 0.150 (on ranks); claimed n/a: AGREES. the 95% CI [-0.593, -0.132] for r = -0.388, resampling 51 edge(s) lies within the claimed range [-1, 0]

System ev71_outlier_edge_diagnostic; 51 rows (1 dropped), level reference; data s1_edges: data/s1_edges.csv

The canvas: x axis s1_edges.min_overlap (1), y axis s1_edges.range_kcal_mol (kcal/mol). 51 points from data/s1_edges.csv; one point is one row. 51 edge(s), all points one colour, because more than 20 colours cannot be read. No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
