# PLANTED_BAD_REFUSED_CONTROL

CONTROL: Eight planted defective shell fixtures (missing PBC, OBC2 leak, quarantined AN139/H08, 500 angstrom half-cell drift, negative seed, wrong 4.0 angstrom radius, omitted Guard-8 k_packed) are all refused by validate_shell_fixture.

binomial_count = 0, 95% CI [0, 0.3694] over 8 fixture_id(s); claimed range [0, 0.5]: AGREES. the exact 95% Clopper-Pearson CI [0, 0.3694] for the share = 0 (0 of 8 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture_id(s), nothing resampled lies within the claimed range [0, 0.5]

System polarizable_explicit_shell_vs_obc2_bench; 8 rows, level test_case; data planted_shell_defects_8: data/planted_shell_defects_8.csv

The canvas: x axis planted_shell_defects_8.falsely_accepted (1), y axis planted_shell_defects_8.falsely_accepted (1). 8 points from data/planted_shell_defects_8.csv; one point is one row. 8 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.5; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
