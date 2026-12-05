# P2_gcmc_f1_beats_standard_frozen

PREDICTION. GCMC F1 exceeds the polar-contact standard's F1 in more than half the receptors, frozen run (ties count as neither).

sign_test = 1, 95% CI [1, 1] over 4 receptor(s); claimed range [0.5, 1]: AGREES. the 95% CI [1, 1] for sign_test = 1 (4 of 4 receptor(s) are the event, exact two-sided binomial p = 0.125 against 0.5), resampling 4 receptor(s) lies within the claimed range [0.5, 1]

System gcmc_placement_f1; 7 rows, level reference; data f1_frozen: data/f1_frozen.csv

The canvas: x axis f1_frozen.d_gcmc_vs_std (dimensionless), y axis f1_frozen.d_gcmc_vs_std (dimensionless). 7 points from data/f1_frozen.csv; one point is one row. 7 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
