# D2_eighteen_of_153_edge_replicates_below_0p03_overlap

FEP_SCATTER_DIAGNOSIS.md line 59: "Across the whole set, 18 of 153 edge-replicates sit below 0.03 minimum overlap." Claimed as the share 18 / 153 = 0.117647..., and 153 is 51 edges by 3 replicates, which is itself a check that the panel is the one the document counted. THE INTERVAL AND THE p TREAT 153 RUNS AS 153 INDEPENDENT TRIALS, AND THEY ARE NOT: they are three runs of each of 51 edges, and an edge with poor overlap tends to have poor overlap in all three, so the width is a LOWER BOUND and the p is optimistic.

binomial_count = 0.1176, 95% CI [0.07124, 0.1795] over 153 edge_replicate(s); claimed 0.1176: AGREES. claimed 0.11764705882352941 lies within the exact 95% Clopper-Pearson CI [0.07124, 0.1795] for the share = 0.1176 (18 of 153 edge_replicate(s) pass, 0 dropped as missing; exact two-sided binomial p = 2.35e-23 against 0.5), 153 independent edge_replicate(s), nothing resampled

System gcmc_fep_scatter; 153 rows, level real; data edge_replicates: data/edge_replicates.csv

The canvas: x axis edge_replicates.overlap_below_0p03 (1), y axis edge_replicates.overlap_below_0p03 (1). 153 points from data/edge_replicates.csv; one point is one row. 153 edge_replicate(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the edge_replicate on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed at 0.117647; estimate at 0.117647. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
