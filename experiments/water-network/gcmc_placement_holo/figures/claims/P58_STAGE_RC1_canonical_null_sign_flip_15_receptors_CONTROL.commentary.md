# P58_STAGE_RC1_canonical_null_sign_flip_15_receptors_CONTROL

RANDOM CONTROL (N = 15 receptors, 2^15 = 32,768 exact sign patterns, floor p = 0.000061): Deterministic SHA-256 receptor-ID-keyed zero-mean draw is invariant to CSV row permutation and stays centered near zero inside [-0.60, 0.60].

sign_flip_mean = 0.04977, 95% CI [-0.08797, 0.1824] over 15 receptor(s); claimed range [-0.6, 0.6]: AGREES. the 95% CI [-0.08797, 0.1824] for sign_flip_mean = 0.04977 (exact two-sided sign-flip p = 0.4937 across 32768 sign patterns, p_floor = 6.1e-05, min_units_required = 6 at p_alpha = 0.05), resampling 15 receptor(s) lies within the claimed range [-0.6, 0.6]

System gcmc_placement_holo; 15 rows, level test_case; data staged_receptors_15: data/staged_receptors_15.csv

The canvas: x axis staged_receptors_15.canonical_stage_null (1), y axis staged_receptors_15.canonical_stage_null (1). 15 points from data/staged_receptors_15.csv; one point is one row. 15 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The value is spread over the receptor on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -0.6; claimed upper bound at 0.6; estimate at 0.049771. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
