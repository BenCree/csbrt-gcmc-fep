# ACT21_CRY1_PF2_minimax3_pose_stability_below_n6_power_floor_cry1

POWER-FLOOR CONTROL (CRY1 minimax subset, N=3 < 6): Mean pose stability margin (2.5 A minus 27.5 ns Arm A ligand RMSD) on 3 CRY1 dual leads has p_floor = 0.25 > 0.05 and must report unverifiable.

sign_flip_mean = -1.198, 95% CI [-3.391, 0.0502] over 3 compound_id(s); claimed range [0, 2.5]: UNVERIFIABLE. cannot be tested yet: 3 compound_id(s) have minimum attainable two-sided sign-flip p = 0.25 (4/8 patterns) > p_alpha = 0.05; at least 6 independent compound_id(s) are required before the test can reach significance (observed mean = -1.198, two-sided sign-flip p = 0.5)

System cry1_cry2_minimax_dual_leads_spo_md; 3 rows, level real; data cry1_minimax_3: data/cry1_minimax_summary_3.csv

The canvas: x axis cry1_minimax_3.arm_a_pose_stability_margin_A (A), y axis cry1_minimax_3.arm_a_pose_stability_margin_A (A). 3 points from data/cry1_minimax_summary_3.csv; one point is one row. 3 compound_id(s), one colour per compound_id, each named in the key (matplotlib tab20). The value is spread over the compound_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 2.5; estimate at -1.19777. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
