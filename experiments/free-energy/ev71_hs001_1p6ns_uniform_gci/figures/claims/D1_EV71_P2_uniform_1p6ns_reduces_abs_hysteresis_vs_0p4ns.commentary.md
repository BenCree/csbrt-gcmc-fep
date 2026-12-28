# D1_EV71_P2_uniform_1p6ns_reduces_abs_hysteresis_vs_0p4ns

Primary prediction (EV-A71 2A HS001, N = 8 paired seeds, exact 2^8 sign flips): scaling uniform Loch from 0.40 ns/window (36 windows) to 1.60 ns/window (44 windows) reduces absolute wet-minus-dry hysteresis by at least 0.25 kcal/mol.

sign_flip_mean = -2.389, 95% CI [-3.271, -1.516] over 8 seed_id(s); claimed range [-10, -0.25]: AGREES. the 95% CI [-3.271, -1.516] for sign_flip_mean = -2.389 (exact two-sided sign-flip p = 0.007812 across 256 sign patterns, p_floor = 0.007812, min_units_required = 6 at p_alpha = 0.05), resampling 8 seed_id(s) lies within the claimed range [-10, -0.25]

System ev71_hs001_1p6ns_uniform_gci; 8 rows, level real; data d1_paired_ev71_uniform_1p6ns_vs_baselines_8: data/d1_paired_ev71_uniform_1p6ns_vs_baselines_8.csv

The canvas: x axis d1_paired_ev71_uniform_1p6ns_vs_baselines_8.uni16_abs_hyst_minus_uni04_abs_hyst_kcal_mol (kcal/mol), y axis d1_paired_ev71_uniform_1p6ns_vs_baselines_8.uni16_abs_hyst_minus_uni04_abs_hyst_kcal_mol (kcal/mol). 8 points from data/d1_paired_ev71_uniform_1p6ns_vs_baselines_8.csv; one point is one row. 8 seed_id(s), one colour per seed_id, each named in the key (matplotlib tab20). The value is spread over the seed_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -10; claimed upper bound at -0.25; estimate at -2.38877. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
