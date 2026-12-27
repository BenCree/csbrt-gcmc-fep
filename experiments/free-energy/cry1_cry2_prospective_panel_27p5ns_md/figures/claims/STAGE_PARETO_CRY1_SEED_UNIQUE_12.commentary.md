# STAGE_PARETO_CRY1_SEED_UNIQUE_12

Collision-free RNG seed assignment across 12 CRY1 minimax-Pareto + KL001 tasks (global uniqueness across all 48 tasks verified in pytest).

binomial_count = 1, 95% CI [0.7354, 1] over 12 task_id(s); claimed range [0.7, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7354, 1] for the share = 1 (12 of 12 task_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.000488 against 0.5), 12 independent task_id(s), nothing resampled lies within the claimed range [0.7, 1]

System cry1_cry2_prospective_panel_27p5ns_md; 12 rows, level reference; data pareto_cry1_12: data/pareto_cry1_12.csv

The canvas: x axis pareto_cry1_12.seed_unique_ok (1), y axis pareto_cry1_12.seed_unique_ok (1). 12 points from data/pareto_cry1_12.csv; one point is one row. 12 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.7; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
