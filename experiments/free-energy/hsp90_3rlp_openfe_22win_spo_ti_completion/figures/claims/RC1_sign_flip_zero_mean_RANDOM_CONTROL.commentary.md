# RC1_sign_flip_zero_mean_RANDOM_CONTROL

RANDOM CONTROL: exact 2^12 sign-flip randomisation over N=12 >= 6 tasks on zero-mean Gaussian control yields null mean.

sign_flip_mean = -0.08749, 95% CI [-0.3346, 0.1479] over 13 task_id(s); claimed 0: AGREES. claimed 0.0 lies within the 95% CI [-0.3346, 0.1479] for sign_flip_mean = -0.08749 (exact two-sided sign-flip p = 0.5264 across 8192 sign patterns, p_floor = 0.000244, min_units_required = 6 at p_alpha = 0.05), resampling 13 task_id(s)

System hsp90_3rlp_openfe_22win_spo_ti_completion; 13 rows, level reference; data openfe_22win_tasks: data/openfe_22win_tasks.csv

The canvas: x axis openfe_22win_tasks.zero_mean_random_control (kcal/mol), y axis openfe_22win_tasks.zero_mean_random_control (kcal/mol). 13 points from data/openfe_22win_tasks.csv; one point is one row. 13 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed at 0; estimate at -0.087492. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
