# ACT21_STAGE_RC1_canonical_null_sign_flip_14_tasks_CONTROL

RANDOM CONTROL: Row-order-invariant sha256(task_id) zero-mean null across N = 14 >= 6 tasks (2^14 = 16,384 exact sign patterns, floor p = 0.000122) stays centered inside [-0.60, 0.60].

sign_flip_mean = 0.03904, 95% CI [-0.1313, 0.1961] over 14 task_id(s); claimed range [-0.6, 0.6]: AGREES. the 95% CI [-0.1313, 0.1961] for sign_flip_mean = 0.03904 (exact two-sided sign-flip p = 0.6611 across 16384 sign patterns, p_floor = 0.000122, min_units_required = 6 at p_alpha = 0.05), resampling 14 task_id(s) lies within the claimed range [-0.6, 0.6]

System cry1_cry2_minimax_dual_leads_spo_md; 14 rows, level test_case; data staged_all_tasks_14: data/staged_all_tasks_14.csv

The canvas: x axis staged_all_tasks_14.canonical_stage_null (1), y axis staged_all_tasks_14.canonical_stage_null (1). 14 points from data/staged_all_tasks_14.csv; one point is one row. 14 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -0.6; claimed upper bound at 0.6; estimate at 0.039042. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
