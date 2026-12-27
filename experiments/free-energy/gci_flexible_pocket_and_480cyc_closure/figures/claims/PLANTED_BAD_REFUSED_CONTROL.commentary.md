# PLANTED_BAD_REFUSED_CONTROL

CONTROL: Eight planted defective fixtures (permeable leak, duplicate seed, 25-cyc mislabeled as 480, quarantined non-PDB, wrong k_packed, 36 windows, low clearance, corrupt SHA-256) are refused with falsely_accepted = 0.

binomial_count = 0, 95% CI [0, 0.3694] over 8 fixture_id(s); claimed range [0, 0.5]: AGREES. the exact 95% Clopper-Pearson CI [0, 0.3694] for the share = 0 (0 of 8 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture_id(s), nothing resampled lies within the claimed range [0, 0.5]

System gci_flexible_pocket_and_480cyc_closure; 8 rows, level test_case; data planted_gci_bad_8: data/planted_gci_bad_8.csv

The canvas: x axis planted_gci_bad_8.falsely_accepted (1), y axis planted_gci_bad_8.falsely_accepted (1). 8 points from data/planted_gci_bad_8.csv; one point is one row. 8 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.5; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
