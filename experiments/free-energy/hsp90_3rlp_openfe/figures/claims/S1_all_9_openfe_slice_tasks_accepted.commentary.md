# S1_all_9_openfe_slice_tasks_accepted

STAGE-1 OPENFE SLICE ACCEPTANCE. All 9 tasks across 3 archetype regimes (cmpd 9 -> cmpd 7 labile with --allow-ring-breaking, cmpd 12 -> cmpd 10 dewet_structural, cmpd 16 -> cmpd 17 intact_structural) x 3 OpenFE hydration modes pass check_hsp90_openfe_run.py.

binomial_count = 1, 95% CI [0.6637, 1] over 9 task_id(s); claimed range [0.65, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6637, 1] for the share = 1 (9 of 9 task_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00391 against 0.5), 9 independent task_id(s), nothing resampled lies within the claimed range [0.65, 1]

System hsp90_3rlp_openfe; 9 rows, level test_case; data slice_runs: data/slice_runs.csv

The canvas: x axis slice_runs.accepted (1), y axis slice_runs.accepted (1). 9 points from data/slice_runs.csv; one point is one row. 9 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.65; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
