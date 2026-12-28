# ACT21_STAGE_KA1_all_6_minimax_complexes_neutral_and_wa1_wa2_verified_KNOWN_ANSWER

KNOWN ANSWER: All 6 minimax dual complexes pass zero-net-charge (|Q_net| <= 0.02 e), WA1/WA2 anchor placement (<= 2.40 A) in spo_hydrated, and WA1/WA2 removal (> 2.60 A) in dry_emptied (6/6 Clopper-Pearson 95% CI [0.541, 1.0]).

binomial_count = 1, 95% CI [0.5407, 1] over 6 complex_id(s); claimed range [0.5, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.5407, 1] for the share = 1 (6 of 6 complex_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.0312 against 0.5), 6 independent complex_id(s), nothing resampled lies within the claimed range [0.5, 1]

System cry1_cry2_minimax_dual_leads_spo_md; 6 rows, level test_case; data staged_cohort_6: data/staged_cohort_6.csv

The canvas: x axis staged_cohort_6.staged_ready_ok (1), y axis staged_cohort_6.staged_ready_ok (1). 6 points from data/staged_cohort_6.csv; one point is one row. 6 complex_id(s), one colour per complex_id, each named in the key (matplotlib tab20). The value is spread over the complex_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
