# WLP_PV_K1_planted_paper_defects_refused

KNOWN ANSWER: Eight planted prose and token defects in config/planted.toml (typed integer, number word, unknown key, drifted verdict, typed verdict word, em dash, banned word, and over-limit Abstract) are all refused (8 of 8 gives [0.631, 1.0]).

binomial_count = 1, 95% CI [0.6915, 1] over 10 fixture(s); claimed range [0.5, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6915, 1] for the share = 1 (10 of 10 fixture(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00195 against 0.5), 10 independent fixture(s), nothing resampled lies within the claimed range [0.5, 1]

System cry1_cry2_water_lead_paper; 10 rows, level toy; data planted_bad: data/planted_bad.csv

The canvas: x axis planted_bad.detected (dimensionless), y axis planted_bad.detected (dimensionless). 10 points from data/planted_bad.csv; one point is one row. 10 fixture(s), one colour per fixture, each named in the key (matplotlib tab20). The value is spread over the fixture on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
