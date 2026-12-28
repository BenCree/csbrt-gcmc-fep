# P52_STAGE_RC1_canonical_null_sign_flip_24_per_engine_CONTROL

RANDOM CONTROL: Row-order-invariant SHA-256 Gaussian null density variates across the 72 staged tasks (24 tasks per engine) remain centered near zero under sign-flip randomization.

sign_flip_mean = -0.000772, 95% CI [-0.001723, 0.000163] over 72 task_uid(s); claimed range [-0.02, 0.02]: AGREES. the 95% CI [-0.001723, 0.0001631] for sign_flip_mean = -0.0007721 (Monte Carlo two-sided sign-flip p = 0.116 across 9999 sign patterns, p_floor = 0.0001, min_units_required = 6 at p_alpha = 0.05), resampling 72 task_uid(s) lies within the claimed range [-0.02, 0.02]

System bulk_tip3p_permeable_engine_ka; 72 rows, level test_case; data staged_tasks_72: data/staged_tasks_72.csv

The canvas: x axis staged_tasks_72.canonical_stage_null_g_mL (g/mL), y axis staged_tasks_72.canonical_stage_null_g_mL (g/mL). 72 points from data/staged_tasks_72.csv; one point is one row. 72 task_uid(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the task_uid on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -0.02; claimed upper bound at 0.02; estimate at -0.000772. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
