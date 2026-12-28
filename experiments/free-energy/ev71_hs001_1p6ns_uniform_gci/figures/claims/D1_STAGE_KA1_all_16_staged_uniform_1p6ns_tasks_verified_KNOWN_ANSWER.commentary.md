# D1_STAGE_KA1_all_16_staged_uniform_1p6ns_tasks_verified_KNOWN_ANSWER

KNOWN ANSWER: All 16 staged uniform 1.60 ns/window tasks match pinned EV-A71 2A HS001 SHA-256 digests, pass Sire sphere geometry with clearance >= 2.00 A, satisfy the 44-window overlap-dense schedule (max dB <= 0.875), and carry seeds disjoint from d3d4, perm_vs_rest, e6, and r2.

binomial_count = 1, 95% CI [0.7941, 1] over 16 task_uid(s); claimed range [0.75, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7941, 1] for the share = 1 (16 of 16 task_uid(s) pass, 0 dropped as missing; exact two-sided binomial p = 3.05e-05 against 0.5), 16 independent task_uid(s), nothing resampled lies within the claimed range [0.75, 1]

System ev71_hs001_1p6ns_uniform_gci; 16 rows, level test_case; data d1_staged_tasks_16: data/d1_staged_tasks_16.csv

The canvas: x axis d1_staged_tasks_16.staging_verified_ok (boolean), y axis d1_staged_tasks_16.staging_verified_ok (boolean). 16 points from data/d1_staged_tasks_16.csv; one point is one row. 16 task_uid(s), one colour per task_uid, each named in the key (matplotlib tab20). The value is spread over the task_uid on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.75; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
