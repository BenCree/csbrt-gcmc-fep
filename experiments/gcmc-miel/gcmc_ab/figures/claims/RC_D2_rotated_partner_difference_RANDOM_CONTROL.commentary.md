# RC_D2_rotated_partner_difference_RANDOM_CONTROL

RANDOM CONTROL. Difference in Spearman correlation between ddg_on_rep1 and ddg_off_rep1 against the edge-rotated standard run ddg_std_rep1_rotated.

spearman_difference r = -0.008, 95% CI [-0.199, +0.183] over 51 edge_id(s), p = 0.93, R² = n/a; claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [-0.199, 0.183] for r = -0.008, resampling 51 edge_id(s)

System gcmc_ab; 51 rows; data matched: data/matched_single_runs.csv

The canvas: x axis matched.ddg_std_rep1_rotated (kcal/mol), y axis ddg_on_rep1, ddg_off_rep1 (kcal/mol). Two-series scatter over the same 51 rows from data/matched_single_runs.csv; one point per series per row. Filled dark circles are ddg_on_rep1 (kcal/mol) and grey triangles are ddg_off_rep1 (kcal/mol); each is named in the key. The solid line is y = x, at 0.6 pt; all three columns are in kcal/mol. The claim is spearman(matched.ddg_std_rep1_rotated, ddg_on_rep1) - spearman(matched.ddg_std_rep1_rotated, ddg_off_rep1); its interval is the paired bootstrap over 51 edge_id(s), stated in the result line above and not drawn on the canvas. No error bars are drawn: the interval in the result line above belongs to the difference, not to any point.
