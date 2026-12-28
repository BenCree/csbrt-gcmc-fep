# P58_HOL_RC1_canonical_receptor_null_sign_flip_CONTROL

RANDOM CONTROL: Deterministic SHA-256 receptor-ID-keyed zero-mean draw across scored receptors is invariant to CSV row permutation and stays inside [-0.60, 0.60].

sign_flip_mean = -0.05864, 95% CI [-0.1947, 0.0815] over 12 receptor(s); claimed range [-0.6, 0.6]: AGREES. the 95% CI [-0.1947, 0.0815] for sign_flip_mean = -0.05864 (exact two-sided sign-flip p = 0.4443 across 4096 sign patterns, p_floor = 0.000488, min_units_required = 6 at p_alpha = 0.05), resampling 12 receptor(s) lies within the claimed range [-0.6, 0.6]

System gcmc_placement_holo; 12 rows, level reference; data holo_f1_per_receptor: data/holo_f1_per_receptor.csv

The canvas: x axis holo_f1_per_receptor.canonical_receptor_null (1), y axis holo_f1_per_receptor.canonical_receptor_null (1). 12 points from data/holo_f1_per_receptor.csv; one point is one row. 12 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The value is spread over the receptor on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -0.6; claimed upper bound at 0.6; estimate at -0.058637. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
