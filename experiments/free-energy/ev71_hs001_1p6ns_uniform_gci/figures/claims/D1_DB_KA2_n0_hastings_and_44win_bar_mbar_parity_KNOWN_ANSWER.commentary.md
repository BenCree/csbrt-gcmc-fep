# D1_DB_KA2_n0_hastings_and_44win_bar_mbar_parity_KNOWN_ANSWER

KNOWN ANSWER: Eight independent checks verify single 50% N = 0 virtual-deletion Hastings masking, exact bit-level (host_rng, hastings_rng) state restoration across multiplexed slots, 44-window schedule invariants, and synthetic Langmuir BAR versus MBAR parity (< 0.05 kcal/mol).

binomial_count = 1, 95% CI [0.6306, 1] over 8 check_id(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 check_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent check_id(s), nothing resampled lies within the claimed range [0.6, 1]

System ev71_hs001_1p6ns_uniform_gci; 8 rows, level toy; data d1_mechanics_checks_8: data/d1_mechanics_checks_8.csv

The canvas: x axis d1_mechanics_checks_8.check_ok (boolean), y axis d1_mechanics_checks_8.check_ok (boolean). 8 points from data/d1_mechanics_checks_8.csv; one point is one row. 8 check_id(s), one colour per check_id, each named in the key (matplotlib tab20). The value is spread over the check_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
