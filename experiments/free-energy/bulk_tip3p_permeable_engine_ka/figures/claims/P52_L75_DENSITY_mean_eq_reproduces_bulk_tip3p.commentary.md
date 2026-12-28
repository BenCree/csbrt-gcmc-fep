# P52_L75_DENSITY_mean_eq_reproduces_bulk_tip3p

PRIMARY TEST: On loch_7p5a_somd2, mu_ex = -6.09 kcal/mol and V_std = 30.345 A^3 are tested against the [0.9558, 1.0158] g/mL bulk TIP3P band in a permeable 8.0 A sphere at 300.0 K across 8 seeds (testing whether the shorter 7.5 A unswitched LJ cutoff shifts density).

mean = 0.9805, 95% CI [0.9787, 0.9823] over 8 seed_id(s); claimed range [0.9558, 1.0158]: AGREES. the 95% CI [0.9787, 0.9823] for mean = 0.9805, resampling 8 seed_id(s) lies within the claimed range [0.9558, 1.0158]

System bulk_tip3p_permeable_engine_ka; 8 rows, level real; data engine_loch_7p5a_somd2_seeds_8: data/engine_loch_7p5a_somd2_seeds_8.csv

The canvas: x axis engine_loch_7p5a_somd2_seeds_8.mean_eq_density_g_mL (g/mL), y axis engine_loch_7p5a_somd2_seeds_8.mean_eq_density_g_mL (g/mL). 8 points from data/engine_loch_7p5a_somd2_seeds_8.csv; one point is one row. 8 seed_id(s), one colour per seed_id, each named in the key (matplotlib tab20). The value is spread over the seed_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.9558; claimed upper bound at 1.0158; estimate at 0.980463. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
