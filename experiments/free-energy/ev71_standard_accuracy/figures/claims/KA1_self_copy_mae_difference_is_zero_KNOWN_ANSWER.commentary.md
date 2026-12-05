# KA1_self_copy_mae_difference_is_zero_KNOWN_ANSWER

KNOWN ANSWER. Self-copy comparison of fep_pooled_dg_kcal_mol against fep_pooled_copy_dg_kcal_mol under mae_difference must return 0.0 with zero-width CI [0, 0].

mae_difference r = +0.000, 95% CI [+0.000, +0.000] over 32 ligand(s), p = 1, R² = n/a; claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [0.000, 0.000] for mae_difference = 0.000, resampling 32 ligand(s)

System ev71_standard_accuracy; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.dg_exp_kcal_mol (kcal/mol), y axis fep_pooled_dg_kcal_mol, fep_pooled_copy_dg_kcal_mol (kcal/mol). Two-series scatter over the same 32 rows from data/ligands.csv; one point per series per row. Filled dark circles are fep_pooled_dg_kcal_mol (kcal/mol) and grey triangles are fep_pooled_copy_dg_kcal_mol (kcal/mol); each is named in the key. The solid line is y = x, at 0.6 pt; all three columns are in kcal/mol. The claim is mean(|fep_pooled_dg_kcal_mol - ligands.dg_exp_kcal_mol|) - mean(|fep_pooled_copy_dg_kcal_mol - ligands.dg_exp_kcal_mol|); its interval is the paired bootstrap over 32 ligand(s), stated in the result line above and not drawn on the canvas. No error bars are drawn: the interval in the result line above belongs to the difference, not to any point.
