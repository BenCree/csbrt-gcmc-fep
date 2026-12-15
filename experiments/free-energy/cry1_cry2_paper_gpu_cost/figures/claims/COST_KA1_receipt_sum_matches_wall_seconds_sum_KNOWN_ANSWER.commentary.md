# COST_KA1_receipt_sum_matches_wall_seconds_sum_KNOWN_ANSWER

KNOWN ANSWER: Per-experiment GPU-hour sums aggregated from recorded gpu_hours columns match independent wall_seconds * gres_gpu / 3600 sums across all 17 upstream experiments.

pearson r = +1.000, 95% CI [+1.000, +1.000] over 17 experiment_id(s), p < 0.0005, R² = 1.000 (on values); claimed range [0.9999, 1]: UNVERIFIABLE. the 95% CI [1.000, 1.000] for r = 1.000, resampling 17 experiment_id(s) straddles a bound of the claimed range [0.9999, 1]; the data cannot tell which side the value is on

System cry1_cry2_paper_gpu_cost; 17 rows, level reference; data stage_costs: data/paper_stage_gpu_costs.csv

The canvas: x axis stage_costs.completed_gpu_hours (GPU-h), y axis stage_costs.wall_div_3600_gpu_hours (GPU-h). 17 points from data/paper_stage_gpu_costs.csv; one point is one row. 17 experiment_id(s), one colour per experiment_id, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in GPU-h. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
