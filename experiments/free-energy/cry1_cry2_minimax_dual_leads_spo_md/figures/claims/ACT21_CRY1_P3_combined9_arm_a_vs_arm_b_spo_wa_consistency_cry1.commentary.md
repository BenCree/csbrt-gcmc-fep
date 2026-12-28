# ACT21_CRY1_P3_combined9_arm_a_vs_arm_b_spo_wa_consistency_cry1

CRY1 ONLY (N=9 compounds in cry1_7dli, 2^9=512): Paired difference between emptied-sphere Arm A SPO-GCMC WA1/WA2 occupancy and pre-hydrated Arm B explicit-water MD WA1/WA2 occupancy lies within [-0.35, 0.35].

sign_flip_mean = -0.01813, 95% CI [-0.1343, 0.1064] over 9 compound_id(s); claimed range [-0.35, 0.35]: AGREES. the 95% CI [-0.1343, 0.1064] for sign_flip_mean = -0.01813 (exact two-sided sign-flip p = 0.793 across 512 sign patterns, p_floor = 0.003906, min_units_required = 6 at p_alpha = 0.05), resampling 9 compound_id(s) lies within the claimed range [-0.35, 0.35]

System cry1_cry2_minimax_dual_leads_spo_md; 9 rows, level real; data cry1_combined_9: data/cry1_combined_9.csv

The canvas: x axis cry1_combined_9.arm_a_minus_arm_b_spo_wa_occ (1), y axis cry1_combined_9.arm_a_minus_arm_b_spo_wa_occ (1). 9 points from data/cry1_combined_9.csv; one point is one row. 9 compound_id(s), one colour per compound_id, each named in the key (matplotlib tab20). The value is spread over the compound_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -0.35; claimed upper bound at 0.35; estimate at -0.018133. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
