# PLANTED_BAD_REFUSED_CONTROL

NEGATIVE CONTROL: 8 planted-bad staging/receipt fixtures (duplicate seed, quarantined non-PDB an139/h08, g0 host, invalid packing k=3, missing t0, nonzero k_CA, ITBM packing > 0.85) are all refused by validate_staging_record.

binomial_count = 0, 95% CI [0, 0.3694] over 8 fixture_id(s); claimed range [0, 0.5]: AGREES. the exact 95% Clopper-Pearson CI [0, 0.3694] for the share = 0 (0 of 8 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture_id(s), nothing resampled lies within the claimed range [0, 0.5]

System cry1_cry2_prospective_panel_27p5ns_md; 8 rows, level test_case; data planted_bad_8: data/planted_bad_8.csv

The canvas: x axis planted_bad_8.falsely_accepted (1), y axis planted_bad_8.falsely_accepted (1). 8 points from data/planted_bad_8.csv; one point is one row. 8 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.5; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
