# L1_3rlp_pocket_leak_below_0p1_waters

STAGE-1 LEAK CHECK. At B = -28 in a 6.0 A sphere centred on the 3 stripped buried 3RLP crystal waters, mean pocket occupancy stays below 0.1 waters over 0.5 ns at 0.2 ps move cadence (job 128017).

mean = 0.0004, 95% CI [0, 0.0012] over 5 block(s); claimed range [-inf, 0.1]: AGREES. the 95% CI [0, 0.0012] for mean = 0.0004, resampling 5 block(s) lies within the claimed range [-inf, 0.1]

System hsp90_3rlp_single_target; 5 rows, level test_case; data calibration_leak_blocks: data/calibration_leak_blocks.csv

The canvas: x axis calibration_leak_blocks.mean_n (waters), y axis calibration_leak_blocks.mean_n (waters). 5 points from data/calibration_leak_blocks.csv; one point is one row. 5 block(s), one colour per block, each named in the key (matplotlib tab20). The value is spread over the block on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed upper bound at 0.1; estimate at 0.0004. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
