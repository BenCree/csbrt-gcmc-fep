# PLANTED_BAD_REFUSED_CONTROL

CONTROL: 8 planted defective ensemble fixtures refused by validator (rigid 0.85 cap leak, quarantined an139/tboc, duplicate seed, decoy labeled active, seconds-as-hours, missing SPO relax, invalid PDB code).

binomial_count = 0, 95% CI [0, 0.3694] over 8 fixture_id(s); claimed range [0, 0.5]: AGREES. the exact 95% Clopper-Pearson CI [0, 0.3694] for the share = 0 (0 of 8 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture_id(s), nothing resampled lies within the claimed range [0, 0.5]

System cry1_cry2_trp399_ensemble_bedroc_rescue; 8 rows, level toy; data planted_bad: data/planted_ensemble_bad_8.csv

The canvas: x axis planted_bad.falsely_accepted (boolean), y axis planted_bad.falsely_accepted (boolean). 8 points from data/planted_ensemble_bad_8.csv; one point is one row. 8 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.5; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
