# ACT21_CRY2_P4_combined9_arm_a_vs_arm_b_spo_rmsd_consistency_cry2

CRY2 ONLY (N=9 compounds, 2^9=512): Paired difference between Arm A SPO-GCMC ligand RMSD and Arm B spo_hydrated explicit-water MD ligand RMSD lies within [-2.0, 2.0] A.

sign_flip_mean = 0.7581, 95% CI [0.1129, 1.786] over 9 compound_id(s); claimed range [-2, 2]: AGREES. the 95% CI [0.1129, 1.786] for sign_flip_mean = 0.7581 (exact two-sided sign-flip p = 0.03906 across 512 sign patterns, p_floor = 0.003906, min_units_required = 6 at p_alpha = 0.05), resampling 9 compound_id(s) lies within the claimed range [-2, 2]

System cry1_cry2_minimax_dual_leads_spo_md; 9 rows, level real; data cry2_combined_9: data/cry2_combined_9.csv

The canvas: x axis cry2_combined_9.arm_a_minus_arm_b_spo_lig_rmsd_A (A), y axis cry2_combined_9.arm_a_minus_arm_b_spo_lig_rmsd_A (A). 9 points from data/cry2_combined_9.csv; one point is one row. 9 compound_id(s), one colour per compound_id, each named in the key (matplotlib tab20). The value is spread over the compound_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -2; claimed upper bound at 2; estimate at 0.758089. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
