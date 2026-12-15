# COST_P3_mean_completed_gpu_hours_per_upstream_experiment

PREDICTION: Mean completed GPU-hours per upstream experiment across all 17 paper directories (so 17 * estimate equals total completed paper GPU-hours) lies within [10.0, 450.0] GPU-h.

mean = 160, 95% CI [46.14, 310.8] over 17 experiment_id(s); claimed range [10, 450]: AGREES. the 95% CI [46.14, 310.8] for mean = 160, resampling 17 experiment_id(s) lies within the claimed range [10, 450]

System cry1_cry2_paper_gpu_cost; 17 rows, level reference; data stage_costs: data/paper_stage_gpu_costs.csv

The canvas: x axis stage_costs.completed_gpu_hours (GPU-h), y axis stage_costs.completed_gpu_hours (GPU-h). 17 points from data/paper_stage_gpu_costs.csv; one point is one row. 17 experiment_id(s), one colour per experiment_id, each named in the key (matplotlib tab20). The value is spread over the experiment_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 10; claimed upper bound at 450; estimate at 159.992. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
