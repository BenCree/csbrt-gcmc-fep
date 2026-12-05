# C3_rowan_best_vs_exp_spearman

Published Rowan reference (docking_am1bcc_0local) Spearman vs dg_exp_kcal_mol (0.6646 in rowan_results_overall_by_run.csv).

spearman r = +0.665 (r - claimed = -4.11e-04), 95% CI [+0.345, +0.861] over 32 ligand(s), p < 0.0005, R² = 0.442 (on ranks); claimed +0.67: AGREES. claimed 0.665 lies within the 95% CI [0.345, 0.861] for r = 0.665, resampling 32 ligand(s)

System ev71_standard_accuracy; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.dg_exp_kcal_mol (kcal/mol), y axis ligands.rowan_docking_am1bcc_0local_dg_kcal_mol (kcal/mol). 32 points from data/ligands.csv; one point is one row. 32 ligand(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in kcal/mol. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
