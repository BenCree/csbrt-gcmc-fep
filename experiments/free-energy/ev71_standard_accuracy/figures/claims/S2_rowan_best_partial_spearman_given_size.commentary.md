# S2_rowan_best_partial_spearman_given_size

Size-controlled partial Spearman correlation between rowan_docking_am1bcc_0local_dg_kcal_mol and dg_exp_kcal_mol holding heavy-atom count fixed via rank residuals.

pearson r = +0.664, 95% CI [+0.375, +0.873] over 32 ligand(s), p < 0.0005, R² = 0.441 (on values); claimed n/a: AGREES. the 95% CI [0.375, 0.873] for r = 0.664, resampling 32 ligand(s) lies within the claimed range [0.3, 1]

System ev71_standard_accuracy; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.resid_dg_exp_given_size (1), y axis ligands.resid_rowan_given_size (1). 32 points from data/ligands.csv; one point is one row. 32 ligand(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
