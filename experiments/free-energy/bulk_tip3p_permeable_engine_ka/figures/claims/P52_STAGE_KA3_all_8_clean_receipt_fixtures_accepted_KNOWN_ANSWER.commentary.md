# P52_STAGE_KA3_all_8_clean_receipt_fixtures_accepted_KNOWN_ANSWER

KNOWN ANSWER: Eight clean synthetic receipts covering loch_12a_switch, grand_10a_dispon, and loch_7p5a_somd2 across empty_eq, overfilled_eq, and failing_twin_m5p5 pass cluster/check_bulk_engine_ka.py.

binomial_count = 1, 95% CI [0.6306, 1] over 8 fixture_id(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture_id(s), nothing resampled lies within the claimed range [0.6, 1]

System bulk_tip3p_permeable_engine_ka; 8 rows, level toy; data clean_receipt_fixtures_8: data/clean_receipt_fixtures_8.csv

The canvas: x axis clean_receipt_fixtures_8.accepted_ok (boolean), y axis clean_receipt_fixtures_8.accepted_ok (boolean). 8 points from data/clean_receipt_fixtures_8.csv; one point is one row. 8 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
