# KA2_inverted_isotherms_refused_by_strict_gci_KNOWN_ANSWER

KNOWN ANSWER. Eight synthetic 36-point curves with planted adjacent-window drops > 0.10 waters must all be detected and refused by gci_analyse.monotonicity_violations (8/8 gives Clopper-Pearson [0.631, 1.0]).

binomial_count = 1, 95% CI [0.6306, 1] over 8 curve_id(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 curve_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent curve_id(s), nothing resampled lies within the claimed range [0.6, 1]

System gci_regime_diagnostic; 8 rows, level toy; data toy_inverted: data/toy_inverted.csv

The canvas: x axis toy_inverted.strict_refused (1), y axis toy_inverted.strict_refused (1). 8 points from data/toy_inverted.csv; one point is one row. 8 curve_id(s), one colour per curve_id, each named in the key (matplotlib tab20). The value is spread over the curve_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
