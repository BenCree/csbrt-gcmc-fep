# K1_a_5ns_run_costs_2_to_6_gpu_hours

PREDICTION, written before the 5 ns sacct records were read. Seen before writing it: seven 2.5 ns tasks of job 78862 took 1:18 to 2:21 wall on one GPU each.

mean = 3.62, 95% CI [3.538, 3.701] over 51 edge_id(s); claimed range [2, 6]: AGREES. the 95% CI [3.538, 3.701] for mean = 3.62, resampling 51 edge_id(s) lies within the claimed range [2, 6]

System ev71_seeded_replicates; 51 rows, level real; data cost_5ns: data/cost_edges_5ns.csv

The canvas: x axis cost_5ns.gpu_hours_completed (GPU h), y axis cost_5ns.gpu_hours_completed (GPU h). 51 points from data/cost_edges_5ns.csv; one point is one row. 51 edge_id(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the edge_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 2; claimed upper bound at 6; estimate at 3.61975. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
