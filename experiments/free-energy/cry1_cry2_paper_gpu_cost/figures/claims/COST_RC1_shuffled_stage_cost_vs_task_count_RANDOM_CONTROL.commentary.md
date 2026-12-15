# COST_RC1_shuffled_stage_cost_vs_task_count_RANDOM_CONTROL

RANDOM CONTROL: Deterministically seeded permutation of per-experiment GPU-hours over canonically sorted experiment_id values removes correlation with completed GPU task count.

spearman r = +0.250, 95% CI [-0.277, +0.648] over 17 experiment_id(s), p = 0.32, R² = 0.063 (on ranks); claimed range [-0.75, 0.75]: AGREES. the 95% CI [-0.277, 0.648] for r = 0.250, resampling 17 experiment_id(s) lies within the claimed range [-0.75, 0.75]

System cry1_cry2_paper_gpu_cost; 17 rows, level reference; data stage_costs: data/paper_stage_gpu_costs.csv

The canvas: x axis stage_costs.n_completed_gpu_tasks (count), y axis stage_costs.permuted_gpu_hours (GPU-h). 17 points from data/paper_stage_gpu_costs.csv; one point is one row. 17 experiment_id(s), one colour per experiment_id, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
