# RC1_permuted_regime_does_not_track_error_gap_RANDOM_CONTROL

RANDOM CONTROL. Seeded permutation (seed 20261204) of the buried-affected water count across water_set edges must show zero rank correlation with the FEP+ minus OpenFE edge error gap.

spearman r = -0.029, 95% CI [-0.267, +0.214] over 8 target(s), p = 0.77, R² = 0.001 (on ranks); claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [-0.267, 0.214] for r = -0.029, resampling 8 target(s)

System water_regime_atlas; 89 rows, level reference; data waterset_edges: data/waterset_edges.csv

The canvas: x axis waterset_edges.n_buried_affected_permuted (1), y axis waterset_edges.fepplus_minus_openfe_abs_err_kcal (kcal/mol). 89 points from data/waterset_edges.csv; one point is one row. 8 target(s), one colour per target, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
