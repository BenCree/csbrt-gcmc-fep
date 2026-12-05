# P1_all_13_edges_and_4_modes_staged_with_zero_charge_change

PREDICTION. All 13 hsp90_kung OpenFE edges (including the 2 ring-breaking edges cmpd 9 -> cmpd 7 and cmpd 9 -> cmpd 8) stage valid manifests across unseeded_dry, crystal_retained, gcmc_seeded, and gcmc_active with chg_diff == 0, crystal_retained restores the 3 stripped buried 3RLP pocket waters (d_min >= 2.0 A, ca_rmsd_a ~ 0.000 A), and unseeded_dry strips pocket waters (13/13 -> Clopper-Pearson [0.753, 1.0]).

binomial_count = 1, 95% CI [0.7529, 1] over 13 edge_id(s); claimed range [0.7, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7529, 1] for the share = 1 (13 of 13 edge_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.000244 against 0.5), 13 independent edge_id(s), nothing resampled lies within the claimed range [0.7, 1]

System hsp90_3rlp_single_target; 13 rows, level reference; data edges: data/edges.csv

The canvas: x axis edges.all_4_modes_staged_ok (1), y axis edges.all_4_modes_staged_ok (1). 13 points from data/edges.csv; one point is one row. 13 edge_id(s), one colour per edge_id, each named in the key (matplotlib tab20). The value is spread over the edge_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.7; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
