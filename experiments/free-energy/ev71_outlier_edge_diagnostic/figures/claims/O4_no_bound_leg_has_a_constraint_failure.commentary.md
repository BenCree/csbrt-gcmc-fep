# O4_no_bound_leg_has_a_constraint_failure

REPRODUCTION of METHODS_GATHERED_2026-12-01.md section (e): "Bound legs: 0 non-PTX minimisation failures" (read there for rep1 and rep2 only; here all three replicates). Constraint class only: the OpenMM context class, which rep1's bound legs do carry from the first launch, is a separate column.

fraction = 0, 95% CI [0, 0] over 52 edge(s); claimed 0: AGREES. claimed 0.0 lies within the 95% CI [0, 0] for fraction = 0, resampling 52 edge(s)

System ev71_outlier_edge_diagnostic; 52 rows, level reference; data s1_edges: data/s1_edges.csv

The canvas: x axis s1_edges.bound_fail_any (1), y axis s1_edges.bound_fail_any (1). 52 points from data/s1_edges.csv; one point is one row. 52 edge(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed at 0; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
