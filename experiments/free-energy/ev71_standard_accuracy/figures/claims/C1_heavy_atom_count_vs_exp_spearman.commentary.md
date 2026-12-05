# C1_heavy_atom_count_vs_exp_spearman

Standard size baseline: negated heavy-atom count vs dg_exp_kcal_mol (Spearman) on the 32 EV-A71 2A compounds.

spearman r = -0.066, 95% CI [-0.399, +0.309] over 32 ligand(s), p = 0.72, R² = 0.004 (on ranks); claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [-0.399, 0.309] for r = -0.066, resampling 32 ligand(s)

System ev71_standard_accuracy; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.dg_exp_kcal_mol (kcal/mol), y axis ligands.neg_heavy_atoms (1). 32 points from data/ligands.csv; one point is one row. 32 ligand(s), all points one colour, because more than 20 colours cannot be read. No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
