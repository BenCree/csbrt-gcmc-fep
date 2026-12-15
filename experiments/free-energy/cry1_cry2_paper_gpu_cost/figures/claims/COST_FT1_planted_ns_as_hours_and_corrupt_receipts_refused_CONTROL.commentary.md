# COST_FT1_planted_ns_as_hours_and_corrupt_receipts_refused_CONTROL

KNOWN ANSWER CONTROL: Eight planted corrupt cost receipts (240 ns billed as GPU-h, negative wall_seconds, NaN gpu_hours, zero-GPU CPU task billed as GPU, minutes divided by 60 instead of 3600, missing end timestamp, duplicate task_uid, and failed exit status) are all refused (0 of 8 accepted gives [0.0, 0.369]).

binomial_count = 0, 95% CI [0, 0.3694] over 8 fixture_id(s); claimed range [0, 0.5]: AGREES. the exact 95% Clopper-Pearson CI [0, 0.3694] for the share = 0 (0 of 8 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture_id(s), nothing resampled lies within the claimed range [0, 0.5]

System cry1_cry2_paper_gpu_cost; 8 rows, level toy; data planted_bad: data/planted_corrupt_cost_receipts_8.csv

The canvas: x axis planted_bad.accepted_ok (boolean), y axis planted_bad.accepted_ok (boolean). 8 points from data/planted_corrupt_cost_receipts_8.csv; one point is one row. 8 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.5; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
