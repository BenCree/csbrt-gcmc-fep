# S1_heavy_atom_change_standard

STANDARD COMPARATOR. Heavy-atom count change |dN_heavy| across an alchemical edge is tested against OpenFE edge absolute error to check whether perturbation size alone accounts for edge errors.

spearman r = -0.095, 95% CI [-0.428, +0.138] over 8 target(s), p = 0.52, R² = 0.009 (on ranks); claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [-0.428, 0.138] for r = -0.095, resampling 8 target(s)

System water_regime_atlas; 89 rows, level reference; data waterset_edges: data/waterset_edges.csv

The canvas: x axis waterset_edges.heavy_atom_diff (1), y axis waterset_edges.openfe_abs_err_kcal (kcal/mol). 89 points from data/waterset_edges.csv; one point is one row. 8 target(s), one colour per target, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
