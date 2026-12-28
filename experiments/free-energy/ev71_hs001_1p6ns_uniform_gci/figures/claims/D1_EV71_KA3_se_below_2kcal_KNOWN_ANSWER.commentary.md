# D1_EV71_KA3_se_below_2kcal_KNOWN_ANSWER

KNOWN ANSWER: Every 44-window 320-cycle uniform Loch GCI run maintains 1D GC-MBAR standard error <= 2.0 kcal/mol across all 8 paired seeds.

binomial_count = 1, 95% CI [0.6306, 1] over 8 seed_id(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 seed_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent seed_id(s), nothing resampled lies within the claimed range [0.6, 1]

System ev71_hs001_1p6ns_uniform_gci; 8 rows, level real; data d1_paired_ev71_uniform_1p6ns_vs_baselines_8: data/d1_paired_ev71_uniform_1p6ns_vs_baselines_8.csv

The canvas: x axis d1_paired_ev71_uniform_1p6ns_vs_baselines_8.se_below_2kcal_ok (boolean), y axis d1_paired_ev71_uniform_1p6ns_vs_baselines_8.se_below_2kcal_ok (boolean). 8 points from data/d1_paired_ev71_uniform_1p6ns_vs_baselines_8.csv; one point is one row. 8 seed_id(s), one colour per seed_id, each named in the key (matplotlib tab20). The value is spread over the seed_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
