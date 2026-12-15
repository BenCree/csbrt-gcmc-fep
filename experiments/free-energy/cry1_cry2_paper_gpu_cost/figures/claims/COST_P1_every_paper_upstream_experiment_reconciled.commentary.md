# COST_P1_every_paper_upstream_experiment_reconciled

PREDICTION: All 17 upstream experiments referenced by cry1_cry2_water_lead_paper reconcile cleanly from per-task wall_seconds * gres_gpu / 3600 receipts or verified CPU-only status (17 of 17 gives exact Clopper-Pearson [0.805, 1.0]).

binomial_count = 1, 95% CI [0.8049, 1] over 17 experiment_id(s); claimed range [0.75, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.8049, 1] for the share = 1 (17 of 17 experiment_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 1.53e-05 against 0.5), 17 independent experiment_id(s), nothing resampled lies within the claimed range [0.75, 1]

System cry1_cry2_paper_gpu_cost; 17 rows, level reference; data stage_costs: data/paper_stage_gpu_costs.csv

The canvas: x axis stage_costs.reconciled_ok (boolean), y axis stage_costs.reconciled_ok (boolean). 17 points from data/paper_stage_gpu_costs.csv; one point is one row. 17 experiment_id(s), one colour per experiment_id, each named in the key (matplotlib tab20). The value is spread over the experiment_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.75; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
