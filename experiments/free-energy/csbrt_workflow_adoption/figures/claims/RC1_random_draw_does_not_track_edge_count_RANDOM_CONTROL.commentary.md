# RC1_random_draw_does_not_track_edge_count_RANDOM_CONTROL

RANDOM CONTROL. A seeded uniform draw per target does not correlate with n_edges across the 8 water_set targets.

spearman r = +0.217, 95% CI [-0.641, +0.899] over 8 target(s), p = 0.6, R² = 0.047 (on ranks); claimed +0.00: UNVERIFIABLE. claimed 0.0 lies within the 95% CI [-0.641, 0.899] for r = 0.217, resampling 8 target(s) — but that interval is 1.540 wide, over the 1.0 at which it stops discriminating. The data cannot tell, which is not the same as the claim holding

System csbrt_workflow_adoption; 8 rows, level reference; data targets: data/targets.csv

The canvas: x axis targets.random_draw (1), y axis targets.n_edges (1). 8 points from data/targets.csv; one point is one row. 8 target(s), one colour per target, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
