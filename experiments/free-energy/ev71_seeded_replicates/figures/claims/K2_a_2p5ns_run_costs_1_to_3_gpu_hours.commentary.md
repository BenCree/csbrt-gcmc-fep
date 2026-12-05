# K2_a_2p5ns_run_costs_1_to_3_gpu_hours

PREDICTION, from the same seven tasks: a 2.5 ns edge-replicate costs 1 to 3 GPU-hours, mean over edges. The cheaper protocol's price, for the owner's choice of runtime.

mean = 1.68, 95% CI [1.602, 1.762] over 42 edge_id(s); claimed range [1, 3]: AGREES. the 95% CI [1.602, 1.762] for mean = 1.68, resampling 42 edge_id(s) lies within the claimed range [1, 3]

System ev71_seeded_replicates; 42 rows, level real; data cost_2p5ns: data/cost_edges_2p5ns.csv

The canvas: x axis cost_2p5ns.gpu_hours_completed (GPU h), y axis cost_2p5ns.gpu_hours_completed (GPU h). 42 points from data/cost_edges_2p5ns.csv; one point is one row. 42 edge_id(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the edge_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 1; claimed upper bound at 3; estimate at 1.67963. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
