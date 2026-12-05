# RC_slice_random_draw_does_not_track_ddg_RANDOM_CONTROL

RANDOM CONTROL on Stage-1 slice. Seeded random draw does not correlate with computed slice ddG.

spearman r = -0.406, 95% CI [-0.685, +0.161] over 12 task_id(s), p = 0.18, R² = 0.165 (on ranks); claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [-0.685, 0.161] for r = -0.406, resampling 12 task_id(s)

System hsp90_3rlp_single_target; 12 rows, level test_case; data slice_runs: data/slice_runs.csv

The canvas: x axis slice_runs.random_draw (1), y axis slice_runs.calc_ddg_kcal (kcal/mol). 12 points from data/slice_runs.csv; one point is one row. 12 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
