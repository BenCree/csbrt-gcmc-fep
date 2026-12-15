# COST_STD1_task_count_tracks_stage_gpu_hours_STANDARD

STANDARD BASELINE: Completed GPU task count per upstream experiment positively ranks total completed GPU-hours per experiment.

spearman r = +0.962, 95% CI [+0.849, +0.997] over 17 experiment_id(s), p < 0.0005, R² = 0.926 (on ranks); claimed range [0.5, 1]: AGREES. the 95% CI [0.849, 0.997] for r = 0.962, resampling 17 experiment_id(s) lies within the claimed range [0.5, 1]

System cry1_cry2_paper_gpu_cost; 17 rows, level reference; data stage_costs: data/paper_stage_gpu_costs.csv

The canvas: x axis stage_costs.n_completed_gpu_tasks (count), y axis stage_costs.completed_gpu_hours (GPU-h). 17 points from data/paper_stage_gpu_costs.csv; one point is one row. 17 experiment_id(s), one colour per experiment_id, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
