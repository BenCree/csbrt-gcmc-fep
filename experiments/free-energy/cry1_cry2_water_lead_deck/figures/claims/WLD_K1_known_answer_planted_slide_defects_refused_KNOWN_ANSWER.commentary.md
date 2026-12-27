# WLD_K1_known_answer_planted_slide_defects_refused_KNOWN_ANSWER

KNOWN ANSWER: All 8 planted slide defects (typed number, number word, typed verdict, em dash, banned word, >25-word sentence, dark conclusion colour, and left-hand misplaced figure) are refused (8/8 gives Clopper-Pearson [0.631, 1.0]).

binomial_count = 1, 95% CI [0.6306, 1] over 8 fixture(s); claimed range [0.5, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 fixture(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture(s), nothing resampled lies within the claimed range [0.5, 1]

System cry1_cry2_water_lead_deck; 8 rows, level toy; data planted_bad: data/planted_bad.csv

The canvas: x axis planted_bad.detected (dimensionless), y axis planted_bad.detected (dimensionless). 8 points from data/planted_bad.csv; one point is one row. 8 fixture(s), one colour per fixture, each named in the key (matplotlib tab20). The value is spread over the fixture on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
