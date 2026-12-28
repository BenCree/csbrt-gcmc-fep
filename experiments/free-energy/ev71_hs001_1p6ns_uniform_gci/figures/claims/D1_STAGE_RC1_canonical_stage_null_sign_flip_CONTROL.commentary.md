# D1_STAGE_RC1_canonical_stage_null_sign_flip_CONTROL

RANDOM CONTROL: Row-order-invariant SHA-256 Gaussian null variates across the 16 staged tasks stay centered near zero under exact 2^16 sign-flip randomization.

sign_flip_mean = 0.09283, 95% CI [-0.05508, 0.2511] over 16 task_uid(s); claimed range [-0.5, 0.5]: AGREES. the 95% CI [-0.05508, 0.2511] for sign_flip_mean = 0.09283 (exact two-sided sign-flip p = 0.2767 across 65536 sign patterns, p_floor = 3.1e-05, min_units_required = 6 at p_alpha = 0.05), resampling 16 task_uid(s) lies within the claimed range [-0.5, 0.5]

System ev71_hs001_1p6ns_uniform_gci; 16 rows, level test_case; data d1_staged_tasks_16: data/d1_staged_tasks_16.csv

The canvas: x axis d1_staged_tasks_16.canonical_stage_null_kcal_mol (kcal/mol), y axis d1_staged_tasks_16.canonical_stage_null_kcal_mol (kcal/mol). 16 points from data/d1_staged_tasks_16.csv; one point is one row. 16 task_uid(s), one colour per task_uid, each named in the key (matplotlib tab20). The value is spread over the task_uid on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -0.5; claimed upper bound at 0.5; estimate at 0.092829. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
