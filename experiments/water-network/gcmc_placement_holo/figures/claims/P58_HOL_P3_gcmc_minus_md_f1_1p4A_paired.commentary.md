# P58_HOL_P3_gcmc_minus_md_f1_1p4A_paired

PAIRED MAGNITUDE PREDICTION: Exact two-sided sign-flip mean of paired (f1_gcmc_1p4A - f1_md_1p4A) across scored receptors is positive by at least +0.02 F1 units.

sign_flip_mean = 0.02773, 95% CI [-0.06593, 0.1137] over 12 receptor(s); claimed range [0.02, 1]: UNVERIFIABLE. the 95% CI [-0.06593, 0.1137] for sign_flip_mean = 0.02773 (exact two-sided sign-flip p = 0.5566 across 4096 sign patterns, p_floor = 0.000488, min_units_required = 6 at p_alpha = 0.05), resampling 12 receptor(s) straddles a bound of the claimed range [0.02, 1]; the data cannot tell which side the value is on

System gcmc_placement_holo; 12 rows, level reference; data holo_f1_per_receptor: data/holo_f1_per_receptor.csv

The canvas: x axis holo_f1_per_receptor.d_gcmc_minus_md_1p4A (1), y axis holo_f1_per_receptor.d_gcmc_minus_md_1p4A (1). 12 points from data/holo_f1_per_receptor.csv; one point is one row. 12 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The value is spread over the receptor on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.02; claimed upper bound at 1; estimate at 0.027731. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
