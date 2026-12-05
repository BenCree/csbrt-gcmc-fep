# KA2_rep1_spearman_reproduces_0p696_KNOWN_ANSWER

KNOWN ANSWER. WLS network solve of fep-runs-rep1 reproduces the documented Spearman correlation against experiment in the [0.68, 0.71] band (0.696 in FEP_SCATTER_DIAGNOSIS.md).

spearman r = +0.696 (r - claimed = -2.52e-04), 95% CI [+0.432, +0.860] over 32 ligand(s), p < 0.0005, R² = 0.484 (on ranks); claimed +0.70: AGREES. claimed 0.696 lies within the 95% CI [0.432, 0.860] for r = 0.696, resampling 32 ligand(s)

System ev71_standard_accuracy; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.dg_exp_kcal_mol (kcal/mol), y axis ligands.fep_rep1_dg_kcal_mol (kcal/mol). 32 points from data/ligands.csv; one point is one row. 32 ligand(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in kcal/mol. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
