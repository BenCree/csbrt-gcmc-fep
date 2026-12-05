# D1_median_mbar_uncertainty_is_0p069

FEP_SCATTER_DIAGNOSIS.md lines 50 to 52: "Median per-edge MBAR uncertainty is 0.069 kcal/mol against a median replicate range of 0.33". With C1 this is the document's argument that the formal uncertainty understates reproducibility by about a factor of five at the median.

median = 0.0686, 95% CI [0.0662, 0.0719] over 153 edge_replicate(s); claimed 0.069: AGREES. claimed 0.069 lies within the 95% CI [0.0662, 0.0719] for median = 0.0686, resampling 153 edge_replicate(s)

System gcmc_fep_scatter; 153 rows, level real; data edge_replicates: data/edge_replicates.csv

The canvas: x axis edge_replicates.uncertainty_kcal_mol (kcal/mol), y axis edge_replicates.uncertainty_kcal_mol (kcal/mol). 153 points from data/edge_replicates.csv; one point is one row. 153 edge_replicate(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the edge_replicate on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed at 0.069; estimate at 0.0686. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
