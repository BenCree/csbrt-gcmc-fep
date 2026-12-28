# P52_STAGE_KA2_adams_b_and_density_algebra_exact_KNOWN_ANSWER

KNOWN ANSWER: Eight analytical state points verify Adams B(mu_ex, R, V_std, T) against csbrt.gci_common.b_from_mu to < 1e-12 and verify standard TIP3P density rho_std = M_H2O / (N_A * V_std * 1e-24) = 0.985832 g/mL.

binomial_count = 1, 95% CI [0.6306, 1] over 8 check_id(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 check_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent check_id(s), nothing resampled lies within the claimed range [0.6, 1]

System bulk_tip3p_permeable_engine_ka; 8 rows, level toy; data adams_algebra_checks_8: data/adams_algebra_checks_8.csv

The canvas: x axis adams_algebra_checks_8.algebra_ok (boolean), y axis adams_algebra_checks_8.algebra_ok (boolean). 8 points from data/adams_algebra_checks_8.csv; one point is one row. 8 check_id(s), one colour per check_id, each named in the key (matplotlib tab20). The value is spread over the check_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
