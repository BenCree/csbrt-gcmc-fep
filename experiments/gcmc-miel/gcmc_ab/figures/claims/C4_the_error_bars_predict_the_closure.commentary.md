# C4_the_error_bars_predict_the_closure

C4. Registered at 0.0, with no prediction either way, and it is the one claim here whose refutation would be good news.

spearman r = +0.537, 95% CI [+0.233, +0.736] over 20 cycle_index(s), p = 0.0015, R² = 0.288 (on ranks); claimed +0.00: REFUTED. claimed 0.0 lies OUTSIDE the 95% CI [0.233, 0.736] for r = 0.537, resampling 20 cycle_index(s)

System gcmc_ab; 120 rows; data cycles: data/ab_cycles.csv

The canvas: x axis cycles.abs_closure_kcal_mol (kcal/mol), y axis cycles.expected_closure_kcal_mol (kcal/mol). 120 points from data/ab_cycles.csv; one point is one row. 20 cycle_index(s), one colour per cycle_index, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in kcal/mol. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
