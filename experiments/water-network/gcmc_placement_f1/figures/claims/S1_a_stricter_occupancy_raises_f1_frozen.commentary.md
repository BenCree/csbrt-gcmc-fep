# S1_a_stricter_occupancy_raises_f1_frozen

PREDICTION, NOT BLIND (the stage-1 table showed low precision at 0.5). F1 at occupancy >= 0.8 exceeds F1 at >= 0.5 in more than half the receptors, frozen run; a tie counts as neither.

sign_test = 0.5, 95% CI [0.1667, 0.8333] over 6 receptor(s); claimed range [0.5, 1]: UNVERIFIABLE. the 95% CI [0.1667, 0.8333] for sign_test = 0.5 (3 of 6 receptor(s) are the event, exact two-sided binomial p = 1 against 0.5), resampling 6 receptor(s) straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on

System gcmc_placement_f1; 7 rows, level reference; data sw_frozen: data/f1_sweep_frozen.csv

The canvas: x axis sw_frozen.d_f1_08_vs_05 (dimensionless), y axis sw_frozen.d_f1_08_vs_05 (dimensionless). 7 points from data/f1_sweep_frozen.csv; one point is one row. 7 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
