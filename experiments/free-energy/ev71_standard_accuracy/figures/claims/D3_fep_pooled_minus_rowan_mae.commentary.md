# D3_fep_pooled_minus_rowan_mae

Paired MAE difference against experiment in kcal/mol: fep_pooled minus Rowan docking_am1bcc_0local (negative means fep_pooled has lower error).

mae_difference r = +0.185, 95% CI [-0.003, +0.377] over 32 ligand(s), p = 0.071, R² = n/a; claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [-0.003, 0.377] for mae_difference = 0.185, resampling 32 ligand(s)

System ev71_standard_accuracy; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.dg_exp_kcal_mol (kcal/mol), y axis fep_pooled_dg_kcal_mol, rowan_docking_am1bcc_0local_dg_kcal_mol (kcal/mol). Two-series scatter over the same 32 rows from data/ligands.csv; one point per series per row. Filled dark circles are fep_pooled_dg_kcal_mol (kcal/mol) and grey triangles are rowan_docking_am1bcc_0local_dg_kcal_mol (kcal/mol); each is named in the key. The solid line is y = x, at 0.6 pt; all three columns are in kcal/mol. The claim is mean(|fep_pooled_dg_kcal_mol - ligands.dg_exp_kcal_mol|) - mean(|rowan_docking_am1bcc_0local_dg_kcal_mol - ligands.dg_exp_kcal_mol|); its interval is the paired bootstrap over 32 ligand(s), stated in the result line above and not drawn on the canvas. No error bars are drawn: the interval in the result line above belongs to the difference, not to any point.
