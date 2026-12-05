# W10_openfe_s0_mean_accepted_moves_at_least_50

STAGE-1 S0 GCMC EXCHANGE. Across 8 independent calibrated Loch GCMC runs (2,000 attempts/cycle, 0.2 ps cadence, 0.5 ns production), mean accepted GCMC moves reach at least 50.

mean = 469.6, 95% CI [427.4, 508.6] over 8 s0_run_id(s); claimed range [50, inf]: AGREES. the 95% CI [427.4, 508.6] for mean = 469.6, resampling 8 s0_run_id(s) lies within the claimed range [50, inf]

System hsp90_3rlp_openfe; 8 rows, level test_case; data s0_calibration: data/s0_calibration.csv

The canvas: x axis s0_calibration.accepted_gcmc_moves (1), y axis s0_calibration.accepted_gcmc_moves (1). 8 points from data/s0_calibration.csv; one point is one row. 8 s0_run_id(s), one colour per s0_run_id, each named in the key (matplotlib tab20). The value is spread over the s0_run_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 50; estimate at 469.625. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
