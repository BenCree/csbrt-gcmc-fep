# K1_site_is_occupied_at_Bequil_KNOWN_ANSWER

KNOWN ANSWER tied to existing data. HS001 has occupancy 1.000 in the 10 A production run of x7259a at B_equil; the window nearest B_equil (-8.5, 0.46 from -8.04) should therefore hold at least one water in at least 90% of blocks.

fraction = 1, 95% CI [1, 1] over 5 block(s); claimed range [0.9, 1]: AGREES. the 95% CI [1, 1] for fraction = 1, resampling 5 block(s) lies within the claimed range [0.9, 1]

System ev71_gci_titration_pilot; 5 rows (175 dropped), level test_case; data blocks: data/blocks.csv

The canvas: x axis blocks.at_bequil_present (1), y axis blocks.at_bequil_present (1). 5 points from data/blocks.csv; one point is one row. 5 block(s), one colour per block, each named in the key (matplotlib tab20). The value is spread over the block on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.9; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
