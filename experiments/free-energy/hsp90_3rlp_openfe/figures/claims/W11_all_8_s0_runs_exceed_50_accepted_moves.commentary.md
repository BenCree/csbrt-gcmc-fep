# W11_all_8_s0_runs_exceed_50_accepted_moves

STAGE-1 S0 GCMC EXCHANGE PER RUN. All 8 calibrated Loch GCMC S0 trajectories independently achieve >= 50 accepted insertion/deletion transitions.

binomial_count = 1, 95% CI [0.6306, 1] over 8 s0_run_id(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 s0_run_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent s0_run_id(s), nothing resampled lies within the claimed range [0.6, 1]

System hsp90_3rlp_openfe; 8 rows, level test_case; data s0_calibration: data/s0_calibration.csv

The canvas: x axis s0_calibration.moves_ge_50 (1), y axis s0_calibration.moves_ge_50 (1). 8 points from data/s0_calibration.csv; one point is one row. 8 s0_run_id(s), one colour per s0_run_id, each named in the key (matplotlib tab20). The value is spread over the s0_run_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
