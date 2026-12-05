# D1b_median_mbar_uncertainty_clustered_on_the_edge

D1 with the bootstrap clustered on the EDGE rather than the run, added 2026-11-15 because the brief for this experiment sets the unit at the edge and never the row. The same 153 values and the same claimed 0.069; only the resampling changes, so the estimate is identical and the interval is the honest one.

median = 0.0686, 95% CI [0.0637, 0.0802] over 51 edge(s); claimed 0.069: AGREES. claimed 0.069 lies within the 95% CI [0.0637, 0.0802] for median = 0.0686, resampling 51 edge(s)

System gcmc_fep_scatter; 153 rows, level real; data edge_replicates: data/edge_replicates.csv

The canvas: x axis edge_replicates.uncertainty_kcal_mol (kcal/mol), y axis edge_replicates.uncertainty_kcal_mol (kcal/mol). 153 points from data/edge_replicates.csv; one point is one row. 51 edge(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed at 0.069; estimate at 0.0686. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
