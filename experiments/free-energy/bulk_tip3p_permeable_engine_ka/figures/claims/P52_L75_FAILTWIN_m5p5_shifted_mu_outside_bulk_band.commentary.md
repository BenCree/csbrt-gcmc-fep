# P52_L75_FAILTWIN_m5p5_shifted_mu_outside_bulk_band

FAILING TWIN PREDICTION (designed to come back refuted): Shifting mu_ex by +0.59 kcal/mol to -5.50 kcal/mol on loch_7p5a_somd2 drives equilibrium sphere density outside the [0.9558, 1.0158] g/mL bulk TIP3P band.

mean = 0.9987, 95% CI [0.9965, 1.002] over 8 seed_id(s); claimed range [0.9558, 1.0158]: AGREES. the 95% CI [0.9965, 1.002] for mean = 0.9987, resampling 8 seed_id(s) lies within the claimed range [0.9558, 1.0158]

System bulk_tip3p_permeable_engine_ka; 8 rows, level real; data engine_loch_7p5a_somd2_seeds_8: data/engine_loch_7p5a_somd2_seeds_8.csv

The canvas: x axis engine_loch_7p5a_somd2_seeds_8.failing_twin_m5p5_density_g_mL (g/mL), y axis engine_loch_7p5a_somd2_seeds_8.failing_twin_m5p5_density_g_mL (g/mL). 8 points from data/engine_loch_7p5a_somd2_seeds_8.csv; one point is one row. 8 seed_id(s), one colour per seed_id, each named in the key (matplotlib tab20). The value is spread over the seed_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.9558; claimed upper bound at 1.0158; estimate at 0.998713. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
