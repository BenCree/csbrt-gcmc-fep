# P52_L12_CLOSURE_KA_overfilled_minus_empty_density_zero_KNOWN_ANSWER

KNOWN ANSWER: On loch_12a_switch (300.0 K, 12.0 A PME, 10 to 12 A switch, no dispersion correction), paired overfilled (110 waters) minus empty (0 waters) equilibrium sphere density converges within [-0.03, 0.03] g/mL across 8 paired seeds.

mean = 0.06773, 95% CI [0.06222, 0.07211] over 8 seed_id(s); claimed range [-0.03, 0.03]: REFUTED. the 95% CI [0.06222, 0.07211] for mean = 0.06773, resampling 8 seed_id(s) lies OUTSIDE the claimed range [-0.03, 0.03]

System bulk_tip3p_permeable_engine_ka; 8 rows, level real; data engine_loch_12a_switch_seeds_8: data/engine_loch_12a_switch_seeds_8.csv

The canvas: x axis engine_loch_12a_switch_seeds_8.overfilled_minus_empty_density_g_mL (g/mL), y axis engine_loch_12a_switch_seeds_8.overfilled_minus_empty_density_g_mL (g/mL). 8 points from data/engine_loch_12a_switch_seeds_8.csv; one point is one row. 8 seed_id(s), one colour per seed_id, each named in the key (matplotlib tab20). The value is spread over the seed_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -0.03; claimed upper bound at 0.03; estimate at 0.06773. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
