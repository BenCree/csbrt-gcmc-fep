# COST_P2_mean_gpu_hours_per_completed_paper_task

PREDICTION: Mean reconciled GPU-hours per completed GPU task across the paper's executed GPU tasks lies within [0.10, 10.0] GPU-h, distinguishing true GPU wall-clock hours from unscaled trajectory nanoseconds.

mean = 2.857, 95% CI [1.637, 3.905] over 12 experiment_id(s); claimed range [0.1, 10]: AGREES. the 95% CI [1.637, 3.905] for mean = 2.857, resampling 12 experiment_id(s) lies within the claimed range [0.1, 10]

System cry1_cry2_paper_gpu_cost; 952 rows, level reference; data task_costs: data/paper_completed_gpu_tasks.csv

The canvas: x axis task_costs.gpu_hours (GPU-h), y axis task_costs.gpu_hours (GPU-h). 952 points from data/paper_completed_gpu_tasks.csv; one point is one row. 12 experiment_id(s), one colour per experiment_id, each named in the key (matplotlib tab20). The value is spread over the experiment_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.1; claimed upper bound at 10; estimate at 2.85701. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
