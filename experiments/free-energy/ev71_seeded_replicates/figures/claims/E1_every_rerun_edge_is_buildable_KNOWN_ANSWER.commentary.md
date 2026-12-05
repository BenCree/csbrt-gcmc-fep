# E1_every_rerun_edge_is_buildable_KNOWN_ANSWER

KNOWN ANSWER, registered 2026-12-02 when the rerun list was built. Every edge on the rerun list is one of the campaign's 52 and has both preparations, so none is dropped by the manifest. 9 of 9 gives Clopper-Pearson [0.664, 1.0], so [0.6, 1.0] agrees only at 9 of 9.

binomial_count = 1, 95% CI [0.6637, 1] over 9 edge(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6637, 1] for the share = 1 (9 of 9 edge(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00391 against 0.5), 9 independent edge(s), nothing resampled lies within the claimed range [0.6, 1]

System ev71_seeded_replicates; 9 rows, level real; data rerun_edges: data/rerun_edges.csv

The canvas: x axis rerun_edges.in_campaign_manifest (1), y axis rerun_edges.in_campaign_manifest (1). 9 points from data/rerun_edges.csv; one point is one row. 9 edge(s), one colour per edge, each named in the key (matplotlib tab20). The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
