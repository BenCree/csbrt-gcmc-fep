# C7_network_table_matches_the_raw_analysis

A SECOND KNOWN ANSWER, and the one that settles which table is authoritative. `fep_network_edges.csv` takes its ddG straight from `analysis.json["relative_binding_free_energy"][0]` (aggregate_fep_network.py:79), so the two are the same quantity by construction and must agree to 1e-4 kcal/mol in all three replicates for all 51 edges. If they agree, the choice between the two tables cannot change any number in this experiment and the decision is moot.

binomial_count = 1, 95% CI [0.9302, 1] over 51 edge(s); claimed range [0.9, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.9302, 1] for the share = 1 (51 of 51 edge(s) pass, 0 dropped as missing; exact two-sided binomial p = 8.88e-16 against 0.5), 51 independent edge(s), nothing resampled lies within the claimed range [0.9, 1]

System gcmc_fep_scatter; 51 rows, level real; data edges: data/edges.csv

The canvas: x axis edges.network_matches_analysis (1), y axis edges.network_matches_analysis (1). 51 points from data/edges.csv; one point is one row. 51 edge(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.9; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
