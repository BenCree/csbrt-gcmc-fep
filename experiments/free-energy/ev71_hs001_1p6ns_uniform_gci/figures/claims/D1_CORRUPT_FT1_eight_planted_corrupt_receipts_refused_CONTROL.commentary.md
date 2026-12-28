# D1_CORRUPT_FT1_eight_planted_corrupt_receipts_refused_CONTROL

CONTROL: Eight planted corrupt 44-window 320-cycle uniform Loch receipts are refused by cluster/check_d1_uniform_gci.py.

binomial_count = 0, 95% CI [0, 0.3694] over 8 fixture_id(s); claimed range [0, 0.37]: AGREES. the exact 95% Clopper-Pearson CI [0, 0.3694] for the share = 0 (0 of 8 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture_id(s), nothing resampled lies within the claimed range [0, 0.37]

System ev71_hs001_1p6ns_uniform_gci; 8 rows, level toy; data d1_corrupt_receipts_8: data/d1_corrupt_receipts_8.csv

The canvas: x axis d1_corrupt_receipts_8.receipt_passed_ok (boolean), y axis d1_corrupt_receipts_8.receipt_passed_ok (boolean). 8 points from data/d1_corrupt_receipts_8.csv; one point is one row. 8 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.37; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
