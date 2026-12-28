# ACT21_STAGE_FT1_zero_of_8_corrupt_receipt_fixtures_accepted_CONTROL

NEGATIVE CONTROL: Two-sided receipt content checker falsely accepts 0 of 8 planted-corrupt QM, Arm A, and Arm B receipts (0/8 Clopper-Pearson 95% CI [0.0, 0.369]).

binomial_count = 0, 95% CI [0, 0.3694] over 8 fixture_id(s); claimed range [0, 0.37]: AGREES. the exact 95% Clopper-Pearson CI [0, 0.3694] for the share = 0 (0 of 8 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture_id(s), nothing resampled lies within the claimed range [0, 0.37]

System cry1_cry2_minimax_dual_leads_spo_md; 8 rows, level toy; data corrupt_receipt_fixtures_8: data/corrupt_receipt_fixtures_8.csv

The canvas: x axis corrupt_receipt_fixtures_8.falsely_accepted (1), y axis corrupt_receipt_fixtures_8.falsely_accepted (1). 8 points from data/corrupt_receipt_fixtures_8.csv; one point is one row. 8 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.37; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
