# S1_all_12_slice_tasks_accepted

STAGE-1 SLICE ACCEPTANCE. All 12 tasks across 3 archetype regimes (cmpd 9 -> cmpd 7 labile with --allow-ring-breaking, cmpd 12 -> cmpd 10 dewet_structural, cmpd 16 -> cmpd 17 intact_structural) x 4 water_modes pass check_hsp90_run.py (12/12 -> Clopper-Pearson [0.735, 1.0]).

binomial_count = 1, 95% CI [0.7354, 1] over 12 task_id(s); claimed range [0.7, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7354, 1] for the share = 1 (12 of 12 task_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.000488 against 0.5), 12 independent task_id(s), nothing resampled lies within the claimed range [0.7, 1]

System hsp90_3rlp_single_target; 12 rows, level test_case; data slice_runs: data/slice_runs.csv

The canvas: x axis slice_runs.accepted (1), y axis slice_runs.accepted (1). 12 points from data/slice_runs.csv; one point is one row. 12 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.7; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
