# A2_every_arm_seeds_from_gcmc_density_series

FEP_SCATTER_DIAGNOSIS.md line 10: "All twelve FEP arms seed their bound leg from a Loch GCMC production frame of the 192-run density series". Expected 12 of 12, read from each prepared edge's bound_input_coordinates path.

binomial_count = 1, 95% CI [0.7354, 1] over 12 arm(s); claimed range [0.5, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7354, 1] for the share = 1 (12 of 12 arm(s) pass, 1 dropped as missing; exact two-sided binomial p = 0.000488 against 0.5), 12 independent arm(s), nothing resampled lies within the claimed range [0.5, 1]

System gcmc_fep_scatter; 12 rows (1 dropped), level real; data arms: data/arms.csv

The canvas: x axis arms.seeds_from_density_series (1), y axis arms.seeds_from_density_series (1). 12 points from data/arms.csv; one point is one row. 12 arm(s), one colour per arm, each named in the key (matplotlib tab20). The value is spread over the arm on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
