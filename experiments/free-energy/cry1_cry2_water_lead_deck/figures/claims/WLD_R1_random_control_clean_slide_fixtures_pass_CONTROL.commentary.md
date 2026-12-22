# WLD_R1_random_control_clean_slide_fixtures_pass_CONTROL

RANDOM CONTROL: All 8 clean token-only ASD-STE100 slide fixtures pass with zero flags (0/8 gives exact Clopper-Pearson [0.000, 0.369]), preventing a reject-all checker from passing WLD_K1.

binomial_count = 0, 95% CI [0, 0.3694] over 8 fixture(s); claimed range [0, 0.5]: AGREES. the exact 95% Clopper-Pearson CI [0, 0.3694] for the share = 0 (0 of 8 fixture(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture(s), nothing resampled lies within the claimed range [0, 0.5]

System cry1_cry2_water_lead_deck; 8 rows, level toy; data planted_clean: data/planted_clean.csv

The canvas: x axis planted_clean.flagged (dimensionless), y axis planted_clean.flagged (dimensionless). 8 points from data/planted_clean.csv; one point is one row. 8 fixture(s), one colour per fixture, each named in the key (matplotlib tab20). The value is spread over the fixture on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.5; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
