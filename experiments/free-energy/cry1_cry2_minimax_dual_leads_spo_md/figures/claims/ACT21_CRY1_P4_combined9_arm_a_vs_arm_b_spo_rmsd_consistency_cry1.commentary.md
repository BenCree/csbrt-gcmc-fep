# ACT21_CRY1_P4_combined9_arm_a_vs_arm_b_spo_rmsd_consistency_cry1

CRY1 ONLY (N=9 compounds in cry1_7dli, 2^9=512): Paired difference between Arm A SPO-GCMC ligand RMSD and Arm B spo_hydrated explicit-water MD ligand RMSD lies within [-2.0, 2.0] A.

sign_flip_mean = 1.094, 95% CI [0.1283, 2.319] over 9 compound_id(s); claimed range [-2, 2]: UNVERIFIABLE. the 95% CI [0.1283, 2.319] for sign_flip_mean = 1.094 (exact two-sided sign-flip p = 0.0625 across 512 sign patterns, p_floor = 0.003906, min_units_required = 6 at p_alpha = 0.05), resampling 9 compound_id(s) straddles a bound of the claimed range [-2, 2]; the data cannot tell which side the value is on

System cry1_cry2_minimax_dual_leads_spo_md; 9 rows, level real; data cry1_combined_9: data/cry1_combined_9.csv

The canvas: x axis cry1_combined_9.arm_a_minus_arm_b_spo_lig_rmsd_A (A), y axis cry1_combined_9.arm_a_minus_arm_b_spo_lig_rmsd_A (A). 9 points from data/cry1_combined_9.csv; one point is one row. 9 compound_id(s), one colour per compound_id, each named in the key (matplotlib tab20). The value is spread over the compound_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -2; claimed upper bound at 2; estimate at 1.09394. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
