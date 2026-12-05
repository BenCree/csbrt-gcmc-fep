# R1_fep_rep1_vs_exp_pearson

fep-runs-rep1 WLS solve vs dg_exp_kcal_mol (Pearson).

pearson r = +0.686, 95% CI [+0.483, +0.836] over 32 ligand(s), p < 0.0005, R² = 0.470 (on values); claimed n/a: AGREES. the 95% CI [0.483, 0.836] for r = 0.686, resampling 32 ligand(s) lies within the claimed range [0.4, 1]

System ev71_standard_accuracy; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.dg_exp_kcal_mol (kcal/mol), y axis ligands.fep_rep1_dg_kcal_mol (kcal/mol). 32 points from data/ligands.csv; one point is one row. 32 ligand(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in kcal/mol. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
