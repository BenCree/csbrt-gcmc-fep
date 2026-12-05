# D5_fep_pooled_minus_size_spearman

Paired Spearman rank correlation difference against experiment: fep_pooled minus negated heavy-atom count on identical 32 ligands.

spearman_difference r = +0.601, 95% CI [+0.040, +1.050] over 32 ligand(s), p = 0.035, R² = n/a; claimed +0.00: REFUTED. claimed 0.0 lies OUTSIDE the 95% CI [0.040, 1.050] for r = 0.601, resampling 32 ligand(s)

System ev71_standard_accuracy; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.dg_exp_kcal_mol (kcal/mol), y axis fep_pooled_dg_kcal_mol (kcal/mol) / neg_heavy_atoms (1). Two-series scatter over the same 32 rows from data/ligands.csv; one point per series per row. Filled dark circles are fep_pooled_dg_kcal_mol (kcal/mol) and grey triangles are neg_heavy_atoms (1); each is named in the key. No reference line is drawn. The claim is spearman(ligands.dg_exp_kcal_mol, fep_pooled_dg_kcal_mol) - spearman(ligands.dg_exp_kcal_mol, neg_heavy_atoms); its interval is the paired bootstrap over 32 ligand(s), stated in the result line above and not drawn on the canvas. No error bars are drawn: the interval in the result line above belongs to the difference, not to any point.
