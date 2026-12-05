# S1_a_stricter_occupancy_raises_f1_free

PREDICTION, NOT BLIND (the stage-1 table showed low precision at 0.5). F1 at occupancy >= 0.8 exceeds F1 at >= 0.5 in more than half the receptors, free run; a tie counts as neither.

sign_test = 0, 95% CI [0, 0] over 11 receptor(s); claimed range [0.5, 1]: REFUTED. the 95% CI [0, 0] for sign_test = 0 (0 of 11 receptor(s) are the event, exact two-sided binomial p = 0.000977 against 0.5), resampling 11 receptor(s) lies OUTSIDE the claimed range [0.5, 1]

System gcmc_placement_f1; 14 rows, level reference; data sw_free: data/f1_sweep_free.csv

The canvas: x axis sw_free.d_f1_08_vs_05 (dimensionless), y axis sw_free.d_f1_08_vs_05 (dimensionless). 14 points from data/f1_sweep_free.csv; one point is one row. 14 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
