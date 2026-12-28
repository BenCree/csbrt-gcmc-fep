# KA1_corrupted_receipts_refused_KNOWN_ANSWER

KNOWN ANSWER: check_openfe_22win_run.py refuses 8 of 8 planted defective 22-window receipts (Clopper-Pearson CI [0.631, 1.0] inside [0.6, 1.0]).

binomial_count = 1, 95% CI [0.6306, 1] over 8 fixture_id(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture_id(s), nothing resampled lies within the claimed range [0.6, 1]

System hsp90_3rlp_openfe_22win_spo_ti_completion; 8 rows, level test_case; data acceptance_corrupted: data/acceptance_corrupted.csv

The canvas: x axis acceptance_corrupted.refused (1), y axis acceptance_corrupted.refused (1). 8 points from data/acceptance_corrupted.csv; one point is one row. 8 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
