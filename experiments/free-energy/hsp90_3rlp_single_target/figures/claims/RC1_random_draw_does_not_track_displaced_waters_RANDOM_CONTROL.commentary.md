# RC1_random_draw_does_not_track_displaced_waters_RANDOM_CONTROL

RANDOM CONTROL. A seeded uniform draw per edge_id does not correlate with n_displaced_buried across the 13 hsp90_kung edges.

spearman r = +0.253, 95% CI [-0.443, +0.739] over 13 edge_id(s), p = 0.41, R² = 0.064 (on ranks); claimed +0.00: UNVERIFIABLE. claimed 0.0 lies within the 95% CI [-0.443, 0.739] for r = 0.253, resampling 13 edge_id(s) — but that interval is 1.182 wide, over the 1.0 at which it stops discriminating. The data cannot tell, which is not the same as the claim holding

System hsp90_3rlp_single_target; 13 rows, level reference; data edges: data/edges.csv

The canvas: x axis edges.random_draw (1), y axis edges.n_displaced_buried (molecules). 13 points from data/edges.csv; one point is one row. 13 edge_id(s), one colour per edge_id, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
