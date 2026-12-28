# P52_G10_SHIFT_POS_m5p5_minus_eq_density_positive_CONTROL

POSITIVE SHIFT CONTROL: Shifting mu_ex from -6.09 to -5.50 kcal/mol on grand_10a_dispon increases paired sphere density by [0.03, 0.25] g/mL across 8 paired seeds (exact 2^8 = 256 sign-flip patterns, N = 8 >= 6).

sign_flip_mean = 0.02074, 95% CI [0.01693, 0.02579] over 8 seed_id(s); claimed range [0.03, 0.25]: REFUTED. the 95% CI [0.01693, 0.02579] for sign_flip_mean = 0.02074 (exact two-sided sign-flip p = 0.007812 across 256 sign patterns, p_floor = 0.007812, min_units_required = 6 at p_alpha = 0.05), resampling 8 seed_id(s) lies OUTSIDE the claimed range [0.03, 0.25]

System bulk_tip3p_permeable_engine_ka; 8 rows, level real; data engine_grand_10a_dispon_seeds_8: data/engine_grand_10a_dispon_seeds_8.csv

The canvas: x axis engine_grand_10a_dispon_seeds_8.m5p5_minus_eq_density_g_mL (g/mL), y axis engine_grand_10a_dispon_seeds_8.m5p5_minus_eq_density_g_mL (g/mL). 8 points from data/engine_grand_10a_dispon_seeds_8.csv; one point is one row. 8 seed_id(s), one colour per seed_id, each named in the key (matplotlib tab20). The value is spread over the seed_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.03; claimed upper bound at 0.25; estimate at 0.020738. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
