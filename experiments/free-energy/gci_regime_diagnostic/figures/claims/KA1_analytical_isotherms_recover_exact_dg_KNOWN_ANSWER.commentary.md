# KA1_analytical_isotherms_recover_exact_dg_KNOWN_ANSWER

KNOWN ANSWER. Eight exact 1-site and cooperative 2-site analytical grand-canonical isotherms evaluated on the 36-point B ladder (-30 to -4) with gci_analyse.compute_df_bind must recover exact dF_bind(N*) within 0.05 kcal/mol for all 8 curves (Clopper-Pearson [0.631, 1.0] inside [0.6, 1.0]).

binomial_count = 1, 95% CI [0.6306, 1] over 8 curve_id(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 curve_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent curve_id(s), nothing resampled lies within the claimed range [0.6, 1]

System gci_regime_diagnostic; 8 rows, level toy; data toy_isotherms: data/toy_isotherms.csv

The canvas: x axis toy_isotherms.abs_err_le_0p05 (1), y axis toy_isotherms.abs_err_le_0p05 (1). 8 points from data/toy_isotherms.csv; one point is one row. 8 curve_id(s), one colour per curve_id, each named in the key (matplotlib tab20). The value is spread over the curve_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
