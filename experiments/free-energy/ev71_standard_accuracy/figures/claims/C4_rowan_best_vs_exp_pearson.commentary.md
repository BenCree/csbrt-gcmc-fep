# C4_rowan_best_vs_exp_pearson

Published Rowan reference (docking_am1bcc_0local) Pearson vs dg_exp_kcal_mol (0.6389 in rowan_results_overall_by_run.csv).

pearson r = +0.639 (r - claimed = -1.14e-04), 95% CI [+0.404, +0.808] over 32 ligand(s), p < 0.0005, R² = 0.408 (on values); claimed +0.64: AGREES. claimed 0.639 lies within the 95% CI [0.404, 0.808] for r = 0.639, resampling 32 ligand(s)

System ev71_standard_accuracy; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.dg_exp_kcal_mol (kcal/mol), y axis ligands.rowan_docking_am1bcc_0local_dg_kcal_mol (kcal/mol). 32 points from data/ligands.csv; one point is one row. 32 ligand(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in kcal/mol. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
