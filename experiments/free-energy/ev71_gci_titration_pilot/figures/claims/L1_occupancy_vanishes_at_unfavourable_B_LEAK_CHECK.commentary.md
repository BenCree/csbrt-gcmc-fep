# L1_occupancy_vanishes_at_unfavourable_B_LEAK_CHECK

THE LEAK CHECK. At B = -30, -28.5 and -27 the GCMC occupancy is about zero, so any water in the 4 A sphere got there by diffusion across the permeable MD boundary.

mean = 0.024, 95% CI [0.014, 0.03467] over 15 block(s); claimed range [-inf, 0.1]: AGREES. the 95% CI [0.014, 0.03467] for mean = 0.024, resampling 15 block(s) lies within the claimed range [-inf, 0.1]

System ev71_gci_titration_pilot; 15 rows, level test_case; data blocks_low_b: data/blocks_low_b.csv

The canvas: x axis blocks_low_b.mean_n (waters), y axis blocks_low_b.mean_n (waters). 15 points from data/blocks_low_b.csv; one point is one row. 15 block(s), one colour per block, each named in the key (matplotlib tab20). The value is spread over the block on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed upper bound at 0.1; estimate at 0.024. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
