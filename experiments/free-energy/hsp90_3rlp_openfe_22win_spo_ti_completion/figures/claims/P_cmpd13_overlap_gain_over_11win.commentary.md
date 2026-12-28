# P_cmpd13_overlap_gain_over_11win

Promoted from context.pending.toml upon N=6 completion (2026-12-28): across 6 independent crystal_retained replicates of hsp90_cmpd_13__to__cmpd_17 (exact 2^6=64 sign patterns, floor p=0.03125 <= 0.05), upgrading from 11 to 22 lambda windows raises minimum adjacent MBAR overlap by at least 0.02 over the 0.0313 11-window baseline.

sign_flip_mean = 0.03676, 95% CI [0.03671, 0.0368] over 6 task_id(s); claimed range [0.02, 1]: AGREES. the 95% CI [0.03671, 0.0368] for sign_flip_mean = 0.03675 (exact two-sided sign-flip p = 0.03125 across 64 sign patterns, p_floor = 0.03125, min_units_required = 6 at p_alpha = 0.05), resampling 6 task_id(s) lies within the claimed range [0.02, 1]

System hsp90_3rlp_openfe_22win_spo_ti_completion; 6 rows, level reference; data cmpd13_22win_tasks: data/cmpd13_22win_tasks.csv

The canvas: x axis cmpd13_22win_tasks.overlap_gain_22win_minus_11win (1), y axis cmpd13_22win_tasks.overlap_gain_22win_minus_11win (1). 6 points from data/cmpd13_22win_tasks.csv; one point is one row. 6 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.02; claimed upper bound at 1; estimate at 0.036755. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
