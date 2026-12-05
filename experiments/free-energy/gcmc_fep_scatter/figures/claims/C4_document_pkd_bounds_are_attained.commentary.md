# C4_document_pkd_bounds_are_attained

The other half of C3: the bounds are not merely containing but TIGHT. Claimed as the share 2 / 32 = 0.0625, one compound at pK_D 5.029 and one at 7.938.

binomial_count = 0.0625, 95% CI [0.007661, 0.2081] over 32 ligand(s); claimed 0.0625: AGREES. claimed 0.0625 lies within the exact 95% Clopper-Pearson CI [0.007661, 0.2081] for the share = 0.0625 (2 of 32 ligand(s) pass, 0 dropped as missing; exact two-sided binomial p = 2.46e-07 against 0.5), 32 independent ligand(s), nothing resampled

System gcmc_fep_scatter; 32 rows, level reference; data ligands: data/ligands.csv

The canvas: x axis ligands.pkd_at_doc_bound (1), y axis ligands.pkd_at_doc_bound (1). 32 points from data/ligands.csv; one point is one row. 32 ligand(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the ligand on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed at 0.0625; estimate at 0.0625. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
