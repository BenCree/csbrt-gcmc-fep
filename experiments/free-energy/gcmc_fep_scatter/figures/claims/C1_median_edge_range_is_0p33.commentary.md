# C1_median_edge_range_is_0p33

FEP_SCATTER_DIAGNOSIS.md line 28: median edge range 0.33 kcal/mol across the 51 edges present in all three replicates. The median and not the mean, because the document's own reading is that the scatter is a few edges and not a general noise level, and a mean over edges would carry the 12.18 failure into every quotation.

median = 0.3322, 95% CI [0.2477, 0.4107] over 51 edge(s); claimed 0.33: AGREES. claimed 0.33 lies within the 95% CI [0.2477, 0.4107] for median = 0.3322, resampling 51 edge(s)

System gcmc_fep_scatter; 51 rows, level real; data edges: data/edges.csv

The canvas: x axis edges.range_kcal_mol (kcal/mol), y axis edges.range_kcal_mol (kcal/mol). 51 points from data/edges.csv; one point is one row. 51 edge(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed at 0.33; estimate at 0.3322. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
