# C13_ddg_mbar_trapped_water_bias_N6_20261228

Dated N=6 addition (2026-12-28, registered after N=6 data existed): retaining crystal waters without GCMC water exchange on the water-displacing hsp90_cmpd_13__to__cmpd_17 edge produces a reproducible positive MBAR ddG bias between 2.0 and 10.0 kcal/mol (<= 5.0 kcal/mol per heavy atom) across 6 independent 22-window seeds (exact 2^6=64 sign patterns, floor p=0.03125 <= 0.05).

sign_flip_mean = 6.759, 95% CI [6.111, 7.458] over 6 task_id(s); claimed range [2, 10]: AGREES. the 95% CI [6.111, 7.458] for sign_flip_mean = 6.759 (exact two-sided sign-flip p = 0.03125 across 64 sign patterns, p_floor = 0.03125, min_units_required = 6 at p_alpha = 0.05), resampling 6 task_id(s) lies within the claimed range [2, 10]

System hsp90_3rlp_openfe_22win_spo_ti_completion; 6 rows, level reference; data cmpd13_22win_tasks: data/cmpd13_22win_tasks.csv

The canvas: x axis cmpd13_22win_tasks.ddg_mbar_minus_exp_kcal (kcal/mol), y axis cmpd13_22win_tasks.ddg_mbar_minus_exp_kcal (kcal/mol). 6 points from data/cmpd13_22win_tasks.csv; one point is one row. 6 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 2; claimed upper bound at 10; estimate at 6.7586. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
