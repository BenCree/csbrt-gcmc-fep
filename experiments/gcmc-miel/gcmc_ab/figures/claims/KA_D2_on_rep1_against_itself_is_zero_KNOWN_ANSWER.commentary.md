# KA_D2_on_rep1_against_itself_is_zero_KNOWN_ANSWER

KNOWN ANSWER. A column compared against a copy of itself under spearman_difference must return exactly 0.0 with a zero-width paired bootstrap interval [0, 0], proving the resampling pairs all three columns on identical drawn edges.

spearman_difference r = +0.000, 95% CI [+0.000, +0.000] over 51 edge_id(s), p = 1, R² = n/a; claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [0.000, 0.000] for r = 0.000, resampling 51 edge_id(s)

System gcmc_ab; 51 rows; data matched: data/matched_single_runs.csv

The canvas: x axis matched.ddg_off_rep2 (kcal/mol), y axis ddg_on_rep1, ddg_on_rep1 (kcal/mol). Two-series scatter over the same 51 rows from data/matched_single_runs.csv; one point per series per row. Filled dark circles are ddg_on_rep1 (kcal/mol) and grey triangles are ddg_on_rep1 (kcal/mol); each is named in the key. The solid line is y = x, at 0.6 pt; all three columns are in kcal/mol. The claim is spearman(matched.ddg_off_rep2, ddg_on_rep1) - spearman(matched.ddg_off_rep2, ddg_on_rep1); its interval is the paired bootstrap over 51 edge_id(s), stated in the result line above and not drawn on the canvas. No error bars are drawn: the interval in the result line above belongs to the difference, not to any point.
