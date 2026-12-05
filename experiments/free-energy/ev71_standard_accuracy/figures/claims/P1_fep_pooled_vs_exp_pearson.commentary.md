# P1_fep_pooled_vs_exp_pearson

Inverse-variance pooled fep-runs WLS solve vs dg_exp_kcal_mol (Pearson).

pearson r = +0.524, 95% CI [+0.259, +0.708] over 32 ligand(s), p = 0.0015, R² = 0.274 (on values); claimed n/a: UNVERIFIABLE. the 95% CI [0.259, 0.708] for r = 0.524, resampling 32 ligand(s) straddles a bound of the claimed range [0.4, 1]; the data cannot tell which side the value is on

System ev71_standard_accuracy; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.dg_exp_kcal_mol (kcal/mol), y axis ligands.fep_pooled_dg_kcal_mol (kcal/mol). 32 points from data/ligands.csv; one point is one row. 32 ligand(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in kcal/mol. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
