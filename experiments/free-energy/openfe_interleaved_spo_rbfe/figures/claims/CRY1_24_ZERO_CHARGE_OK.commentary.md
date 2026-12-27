# CRY1_24_ZERO_CHARGE_OK

All 8 CRY1 star-map leads verified ligand_charge_e == 0 against stage3_water_scored_candidates.csv and staged_cohort_12.csv (charged ITBM_13188, ITBM_31109, ITBM_31978, ITBM_32191 excluded).

binomial_count = 1, 95% CI [0.8575, 1] over 24 task_id(s); claimed range [0.85, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.8575, 1] for the share = 1 (24 of 24 task_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 1.19e-07 against 0.5), 24 independent task_id(s), nothing resampled lies within the claimed range [0.85, 1]

System openfe_interleaved_spo_rbfe; 24 rows, level reference; data cry1_24_tasks: data/cry1_24_tasks.csv

The canvas: x axis cry1_24_tasks.zero_charge_ok (1), y axis cry1_24_tasks.zero_charge_ok (1). 24 points from data/cry1_24_tasks.csv; one point is one row. 24 task_id(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.85; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
