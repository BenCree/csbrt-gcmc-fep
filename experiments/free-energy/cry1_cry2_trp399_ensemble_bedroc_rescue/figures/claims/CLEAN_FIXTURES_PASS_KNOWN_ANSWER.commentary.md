# CLEAN_FIXTURES_PASS_KNOWN_ANSWER

KNOWN ANSWER: 8 clean deposited RCSB ensemble fixtures accepted by the same validator.

binomial_count = 1, 95% CI [0.6306, 1] over 8 fixture_id(s); claimed range [0.5, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture_id(s), nothing resampled lies within the claimed range [0.5, 1]

System cry1_cry2_trp399_ensemble_bedroc_rescue; 8 rows, level toy; data clean_fixtures: data/clean_ensemble_fixtures_8.csv

The canvas: x axis clean_fixtures.accepted_ok (boolean), y axis clean_fixtures.accepted_ok (boolean). 8 points from data/clean_ensemble_fixtures_8.csv; one point is one row. 8 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
