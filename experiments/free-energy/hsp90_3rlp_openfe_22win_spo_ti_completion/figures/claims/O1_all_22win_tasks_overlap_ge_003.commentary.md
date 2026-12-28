# O1_all_22win_tasks_overlap_ge_003

Upgrading to 22 lambda windows lifts minimum adjacent MBAR overlap >= 0.03 on all 12 tasks (12/12 Clopper-Pearson lower bound 0.735 >= 0.70).

binomial_count = 1, 95% CI [0.7529, 1] over 13 task_id(s); claimed range [0.7, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7529, 1] for the share = 1 (13 of 13 task_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.000244 against 0.5), 13 independent task_id(s), nothing resampled lies within the claimed range [0.7, 1]

System hsp90_3rlp_openfe_22win_spo_ti_completion; 13 rows, level reference; data openfe_22win_tasks: data/openfe_22win_tasks.csv

The canvas: x axis openfe_22win_tasks.overlap_ge_003 (1), y axis openfe_22win_tasks.overlap_ge_003 (1). 13 points from data/openfe_22win_tasks.csv; one point is one row. 13 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.7; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
