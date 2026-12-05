# R6_fep_rep3_vs_exp_spearman

fep-runs-rep3 WLS solve vs dg_exp_kcal_mol (Spearman).

spearman r = +0.042, 95% CI [-0.354, +0.423] over 32 ligand(s), p = 0.81, R² = 0.002 (on ranks); claimed n/a: UNVERIFIABLE. the 95% CI [-0.354, 0.423] for r = 0.042, resampling 32 ligand(s) straddles a bound of the claimed range [0.4, 1]; the data cannot tell which side the value is on

System ev71_standard_accuracy; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.dg_exp_kcal_mol (kcal/mol), y axis ligands.fep_rep3_dg_kcal_mol (kcal/mol). 32 points from data/ligands.csv; one point is one row. 32 ligand(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in kcal/mol. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
