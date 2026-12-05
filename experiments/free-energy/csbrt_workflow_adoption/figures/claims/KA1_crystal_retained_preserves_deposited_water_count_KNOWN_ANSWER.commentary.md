# KA1_crystal_retained_preserves_deposited_water_count_KNOWN_ANSWER

KNOWN ANSWER. Under water_mode=crystal_retained, normalize_receptor must preserve the exact number of unique water molecules deposited in protein.pdb for all 8 targets.

binomial_count = 1, 95% CI [0.6306, 1] over 8 target(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 target(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent target(s), nothing resampled lies within the claimed range [0.6, 1]

System csbrt_workflow_adoption; 8 rows, level reference; data targets: data/targets.csv

The canvas: x axis targets.crystal_water_exact_match (1), y axis targets.crystal_water_exact_match (1). 8 points from data/targets.csv; one point is one row. 8 target(s), one colour per target, each named in the key (matplotlib tab20). The value is spread over the target on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
