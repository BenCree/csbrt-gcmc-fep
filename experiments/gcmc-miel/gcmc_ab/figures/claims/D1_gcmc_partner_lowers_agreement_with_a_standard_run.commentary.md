# D1_gcmc_partner_lowers_agreement_with_a_standard_run

G1 and R1 as registered predict that the sampler changes nothing, so swapping the partner of a standard run from a standard run to a GCMC run changes the agreement by nothing: 0.0 inside the paired interval. R2's reading rule: a difference whose interval lies below 0 is the only pattern that means GCMC changed something.

spearman_difference r = -0.040, 95% CI [-0.358, +0.276] over 51 edge_id(s), p = 0.83, R² = n/a; claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [-0.358, 0.276] for r = -0.040, resampling 51 edge_id(s)

System gcmc_ab; 51 rows; data matched: data/matched_single_runs.csv

The canvas: x axis matched.ddg_std_rep2 (kcal/mol), y axis ddg_gcmc_rep1, ddg_std_rep1 (kcal/mol). Two-series scatter over the same 51 rows from data/matched_single_runs.csv; one point per series per row. Filled dark circles are ddg_gcmc_rep1 (kcal/mol) and grey triangles are ddg_std_rep1 (kcal/mol); each is named in the key. The solid line is y = x, at 0.6 pt; all three columns are in kcal/mol. The claim is spearman(matched.ddg_std_rep2, ddg_gcmc_rep1) - spearman(matched.ddg_std_rep2, ddg_std_rep1); its interval is the paired bootstrap over 51 edge_id(s), stated in the result line above and not drawn on the canvas. No error bars are drawn: the interval in the result line above belongs to the difference, not to any point.
