# C2_same_cycles_close_badly_in_both_arms

C2. Registered at 0.0 and PREDICTED TO BE REFUTED, positively, and registered at zero rather than at one deliberately. `ledger/ERRORS.md` #310 records that a claim at exactly 1.0 returns a verdict measuring the bootstrap's resolution rather than the science, because a resampled correlation reaches the boundary only when some resamples are perfectly monotone.

spearman r = +0.845, 95% CI [+0.585, +0.961] over 20 cycle_index(s), p < 0.0005, R² = 0.714 (on ranks); claimed +0.00: REFUTED. claimed 0.0 lies OUTSIDE the 95% CI [0.585, 0.961] for r = 0.845, resampling 20 cycle_index(s)

System gcmc_ab; 20 rows; data cycle_pairs: data/ab_cycle_pairs.csv

The canvas: x axis cycle_pairs.abs_closure_gcmc_on (kcal/mol), y axis cycle_pairs.abs_closure_gcmc_off (kcal/mol). 20 points from data/ab_cycle_pairs.csv; one point is one row. 20 cycle_index(s), one colour per cycle_index, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in kcal/mol. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
