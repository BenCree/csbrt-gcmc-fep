# ACT21_QM_KA1_500_vs_505A_halfcell_nonpbc_leakage_within_0p05_kcal_KNOWN_ANSWER

KNOWN ANSWER: All 16 supermolecular 500.0 A vs 505.0 A half-cell non-PBC displacement checks across MACE-POLAR-1M float64 and UMA FP32 satisfy |E_disp| <= 0.05 kcal/mol (16/16 CI [0.794, 1.0]).

binomial_count = 1, 95% CI [0.7941, 1] over 16 qm_control_id(s); claimed range [0.78, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7941, 1] for the share = 1 (16 of 16 qm_control_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 3.05e-05 against 0.5), 16 independent qm_control_id(s), nothing resampled lies within the claimed range [0.78, 1]

System cry1_cry2_minimax_dual_leads_spo_md; 16 rows, level test_case; data qm_displaced_controls_16: data/qm_displaced_controls_16.csv

The canvas: x axis qm_displaced_controls_16.displaced_zero_ok (1), y axis qm_displaced_controls_16.displaced_zero_ok (1). 16 points from data/qm_displaced_controls_16.csv; one point is one row. 16 qm_control_id(s), one colour per qm_control_id, each named in the key (matplotlib tab20). The value is spread over the qm_control_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.78; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
