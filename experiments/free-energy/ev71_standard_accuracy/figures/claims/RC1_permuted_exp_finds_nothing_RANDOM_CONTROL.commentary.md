# RC1_permuted_exp_finds_nothing_RANDOM_CONTROL

RANDOM CONTROL. Seeded permutation of dg_exp_kcal_mol against fep_pooled_dg_kcal_mol should hold around 0.0 and display the 32-ligand resolution floor.

spearman r = -0.051, 95% CI [-0.414, +0.332] over 32 ligand(s), p = 0.79, R² = 0.003 (on ranks); claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [-0.414, 0.332] for r = -0.051, resampling 32 ligand(s)

System ev71_standard_accuracy; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.dg_exp_permuted_kcal_mol (kcal/mol), y axis ligands.fep_pooled_dg_kcal_mol (kcal/mol). 32 points from data/ligands.csv; one point is one row. 32 ligand(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in kcal/mol. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
