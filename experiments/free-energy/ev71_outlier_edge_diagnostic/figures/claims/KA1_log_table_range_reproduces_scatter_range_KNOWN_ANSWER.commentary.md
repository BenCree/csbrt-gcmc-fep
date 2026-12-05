# KA1_log_table_range_reproduces_scatter_range_KNOWN_ANSWER

KNOWN ANSWER. The same 51 ranges computed two ways: here from each replicate's analysis.json, in gcmc_fep_scatter from the network fit table (whose C7 claim matched it to the raw analysis).

spearman r = +1.000, 95% CI [+1.000, +1.000] over 51 edge(s), p < 0.0005, R² = 1.000 (on ranks); claimed n/a: AGREES. the 95% CI [1.000, 1.000] for r = 1.000, resampling 51 edge(s) lies within the claimed range [0.9999, 1]

System ev71_outlier_edge_diagnostic; 51 rows (1 dropped), level reference; data s1_edges: data/s1_edges.csv

The canvas: x axis s1_edges.range_kcal_mol (kcal/mol), y axis s1_edges.scatter_range_kcal_mol (kcal/mol). 51 points from data/s1_edges.csv; one point is one row. 51 edge(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in kcal/mol. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
