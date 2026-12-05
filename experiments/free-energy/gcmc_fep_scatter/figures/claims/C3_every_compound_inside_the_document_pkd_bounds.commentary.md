# C3_every_compound_inside_the_document_pkd_bounds

FEP_SCATTER_DIAGNOSIS.md lines 44 to 46: "The experimental affinities of all 32 compounds span 3.97 kcal/mol, from pK_D 5.029 to 7.938." Expected 32 of 32 inside those bounds. With C4 this pins the span to (7.938 - 5.029) * 1.364247 = 3.97 kcal/mol without a span estimator.

binomial_count = 1, 95% CI [0.8911, 1] over 32 ligand(s); claimed range [0.85, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.8911, 1] for the share = 1 (32 of 32 ligand(s) pass, 0 dropped as missing; exact two-sided binomial p = 4.66e-10 against 0.5), 32 independent ligand(s), nothing resampled lies within the claimed range [0.85, 1]

System gcmc_fep_scatter; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.pkd_within_doc_bounds (1), y axis ligands.pkd_within_doc_bounds (1). 32 points from data/ligands.csv; one point is one row. 32 ligand(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the ligand on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.85; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
