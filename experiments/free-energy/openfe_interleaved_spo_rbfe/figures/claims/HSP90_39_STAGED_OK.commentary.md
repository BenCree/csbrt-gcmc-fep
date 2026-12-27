# HSP90_39_STAGED_OK

All 13 real Hsp90 3RLP edges from hsp90_3rlp_openfe/data/edges.csv and full_195_tasks.tsv staged x 3 replicates (39 tasks) with W903 tracking on cmpd_13->cmpd_17 and 22-window flags on ring-breaking edges.

binomial_count = 1, 95% CI [0.9097, 1] over 39 task_id(s); claimed range [0.9, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.9097, 1] for the share = 1 (39 of 39 task_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 3.64e-12 against 0.5), 39 independent task_id(s), nothing resampled lies within the claimed range [0.9, 1]

System openfe_interleaved_spo_rbfe; 39 rows, level reference; data hsp90_39_tasks: data/hsp90_39_tasks.csv

The canvas: x axis hsp90_39_tasks.staged_ok (1), y axis hsp90_39_tasks.staged_ok (1). 39 points from data/hsp90_39_tasks.csv; one point is one row. 39 task_id(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.9; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
