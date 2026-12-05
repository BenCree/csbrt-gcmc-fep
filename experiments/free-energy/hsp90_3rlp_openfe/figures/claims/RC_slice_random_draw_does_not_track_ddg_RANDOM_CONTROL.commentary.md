# RC_slice_random_draw_does_not_track_ddg_RANDOM_CONTROL

RANDOM CONTROL on Stage-1 OpenFE slice. Seeded random draw does not correlate with computed slice ddG.

spearman r = -0.067, 95% CI [-0.893, +0.744] over 9 task_id(s), p = 0.89, R² = 0.004 (on ranks); claimed +0.00: UNVERIFIABLE. claimed 0.0 lies within the 95% CI [-0.893, 0.744] for r = -0.067, resampling 9 task_id(s) — but that interval is 1.636 wide, over the 1.0 at which it stops discriminating. The data cannot tell, which is not the same as the claim holding

System hsp90_3rlp_openfe; 9 rows, level test_case; data slice_runs: data/slice_runs.csv

The canvas: x axis slice_runs.random_draw (1), y axis slice_runs.calc_ddg_kcal (kcal/mol). 9 points from data/slice_runs.csv; one point is one row. 9 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
