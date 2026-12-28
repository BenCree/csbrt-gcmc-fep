# P52_G10_RC_canonical_null_sign_flip_CONTROL

RANDOM CONTROL: Row-order-invariant SHA-256 Gaussian null variates across the 8 grand_10a_dispon seeds remain within [-0.02, 0.02] g/mL under exact 2^8 = 256 sign-flip enumeration.

sign_flip_mean = -0.001554, 95% CI [-0.003842, 0.00034] over 8 seed_id(s); claimed range [-0.02, 0.02]: AGREES. the 95% CI [-0.003842, 0.0003397] for sign_flip_mean = -0.001554 (exact two-sided sign-flip p = 0.2422 across 256 sign patterns, p_floor = 0.007812, min_units_required = 6 at p_alpha = 0.05), resampling 8 seed_id(s) lies within the claimed range [-0.02, 0.02]

System bulk_tip3p_permeable_engine_ka; 8 rows, level real; data engine_grand_10a_dispon_seeds_8: data/engine_grand_10a_dispon_seeds_8.csv

The canvas: x axis engine_grand_10a_dispon_seeds_8.canonical_null_g_mL (g/mL), y axis engine_grand_10a_dispon_seeds_8.canonical_null_g_mL (g/mL). 8 points from data/engine_grand_10a_dispon_seeds_8.csv; one point is one row. 8 seed_id(s), one colour per seed_id, each named in the key (matplotlib tab20). The value is spread over the seed_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -0.02; claimed upper bound at 0.02; estimate at -0.001554. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
