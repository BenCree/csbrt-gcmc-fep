# D1_EV71_P3_spo_1p2ns_beats_uniform_1p6ns_acceptance_and_closure

Primary mechanism contrast (EV-A71 2A HS001, N = 8 paired seeds, exact 2^8 sign flips): 1.20 ns/window 44-window SPO-GCI retains smaller absolute hysteresis than 1.60 ns/window 44-window uniform Loch by at least 0.25 kcal/mol despite 25% less MD time.

sign_flip_mean = 2.578, 95% CI [1.966, 3.045] over 8 seed_id(s); claimed range [0.25, 10]: AGREES. the 95% CI [1.966, 3.045] for sign_flip_mean = 2.578 (exact two-sided sign-flip p = 0.007812 across 256 sign patterns, p_floor = 0.007812, min_units_required = 6 at p_alpha = 0.05), resampling 8 seed_id(s) lies within the claimed range [0.25, 10]

System ev71_hs001_1p6ns_uniform_gci; 8 rows, level real; data d1_paired_ev71_uniform_1p6ns_vs_baselines_8: data/d1_paired_ev71_uniform_1p6ns_vs_baselines_8.csv

The canvas: x axis d1_paired_ev71_uniform_1p6ns_vs_baselines_8.uni16_abs_hyst_minus_spo12_abs_hyst_kcal_mol (kcal/mol), y axis d1_paired_ev71_uniform_1p6ns_vs_baselines_8.uni16_abs_hyst_minus_spo12_abs_hyst_kcal_mol (kcal/mol). 8 points from data/d1_paired_ev71_uniform_1p6ns_vs_baselines_8.csv; one point is one row. 8 seed_id(s), one colour per seed_id, each named in the key (matplotlib tab20). The value is spread over the seed_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.25; claimed upper bound at 10; estimate at 2.57846. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
