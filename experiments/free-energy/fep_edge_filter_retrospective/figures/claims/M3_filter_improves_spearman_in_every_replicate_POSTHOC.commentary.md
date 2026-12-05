# M3_filter_improves_spearman_in_every_replicate_POSTHOC

POST-HOC, AND EXPECTED UNVERIFIABLE. 3 of 3 gives a Clopper-Pearson interval of [0.292, 1.0], which straddles 0.5, so this claim cannot resolve however the numbers fall. Registered so that nobody reads 3 improvements out of 3 replicates as established.

binomial_count = 0.6667, 95% CI [0.0943, 0.9916] over 3 replicate(s); claimed range [0.5, 1]: UNVERIFIABLE. the exact 95% Clopper-Pearson CI [0.0943, 0.9916] for the share = 0.6667 (2 of 3 replicate(s) pass, 0 dropped as missing; exact two-sided binomial p = 1 against 0.5), 3 independent replicate(s), nothing resampled straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on

System fep_edge_filter_retrospective; 3 rows, level reference; data filter_replicates: data/filter_replicates.csv

The canvas: x axis filter_replicates.spearman_improved (1), y axis filter_replicates.spearman_improved (1). 3 points from data/filter_replicates.csv; one point is one row. 3 replicate(s), one colour per replicate, each named in the key (matplotlib tab20). The value is spread over the replicate on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 0.666667. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
