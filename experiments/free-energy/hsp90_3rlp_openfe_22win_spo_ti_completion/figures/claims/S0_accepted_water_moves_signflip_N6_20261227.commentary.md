# S0_accepted_water_moves_signflip_N6_20261227

Dated N=6 addition (2026-12-27): across N=6 independent screened 6D SPO-GCMC S0 replicates (exact 2^6=64 sign patterns, floor p=2/64=0.03125 <= 0.05), accepted water exchange moves strictly exceed 50 moves per 0.5 ns run.

sign_flip_mean = 1113, 95% CI [1062, 1157] over 6 s0_run_id(s); claimed range [50, inf]: AGREES. the 95% CI [1062, 1157] for sign_flip_mean = 1113 (exact two-sided sign-flip p = 0.03125 across 64 sign patterns, p_floor = 0.03125, min_units_required = 6 at p_alpha = 0.05), resampling 6 s0_run_id(s) lies within the claimed range [50, inf]

System hsp90_3rlp_openfe_22win_spo_ti_completion; 6 rows, level test_case; data s0_spo_runs: data/s0_spo_runs.csv

The canvas: x axis s0_spo_runs.accepted_moves (1), y axis s0_spo_runs.accepted_moves (1). 6 points from data/s0_spo_runs.csv; one point is one row. 6 s0_run_id(s), one colour per s0_run_id, each named in the key (matplotlib tab20). The value is spread over the s0_run_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 50; estimate at 1112.83. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
