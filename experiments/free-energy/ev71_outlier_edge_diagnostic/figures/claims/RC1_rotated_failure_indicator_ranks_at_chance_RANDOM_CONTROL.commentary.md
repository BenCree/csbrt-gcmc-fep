# RC1_rotated_failure_indicator_ranks_at_chance_RANDOM_CONTROL

RANDOM CONTROL for O1. The failure column rotated by half the cohort, same number of positives, same ranges.

roc_auc r = +0.356, 95% CI [+0.096, +0.564] over 51 edge(s), p = 0.37, R² = n/a; claimed +0.50: AGREES. claimed 0.5 lies within the 95% CI [0.096, 0.564] for r = 0.356, resampling 51 edge(s)

System ev71_outlier_edge_diagnostic; 51 rows (1 dropped), level reference; data s1_edges: data/s1_edges.csv

The canvas: x axis s1_edges.free_fail_rotated (1), y axis s1_edges.range_kcal_mol (kcal/mol). 51 points from data/s1_edges.csv; one point is one row. 51 edge(s), all points one colour, because more than 20 colours cannot be read. No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
