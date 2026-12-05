# O1_failed_free_leg_edges_rank_high_on_replicate_range

PREDICTION from the free-leg placement hypothesis (METHODS_GATHERED_2026-12-01.md, section (e)): an edge whose free leg failed to minimise is more likely than one that did not to have a wide replicate range, so the AUC of the failure indicator against range is above chance. The weakest form of the hypothesis is registered, so a refutation is the stronger statement. 3 positive edges of 51 (counted above); retrospective.

roc_auc r = +0.333, 95% CI [+0.000, +0.680] over 51 edge(s), p = 0.37, R² = n/a; claimed n/a: UNVERIFIABLE. the 95% CI [0.000, 0.680] for r = 0.333, resampling 51 edge(s) straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on

System ev71_outlier_edge_diagnostic; 51 rows (1 dropped), level reference; data s1_edges: data/s1_edges.csv

The canvas: x axis s1_edges.free_fail_any (1), y axis s1_edges.range_kcal_mol (kcal/mol). 51 points from data/s1_edges.csv; one point is one row. 51 edge(s), all points one colour, because more than 20 colours cannot be read. No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
