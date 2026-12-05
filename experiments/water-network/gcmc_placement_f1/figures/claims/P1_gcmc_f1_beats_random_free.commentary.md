# P1_gcmc_f1_beats_random_free

PREDICTION. GCMC F1 exceeds the random control's mean F1 in more than half the receptors, free run.

sign_test = 0.7857, 95% CI [0.5714, 1] over 14 receptor(s); claimed range [0.5, 1]: AGREES. the 95% CI [0.5714, 1] for sign_test = 0.7857 (11 of 14 receptor(s) are the event, exact two-sided binomial p = 0.0574 against 0.5), resampling 14 receptor(s) lies within the claimed range [0.5, 1]

System gcmc_placement_f1; 14 rows, level reference; data f1_free: data/f1_free.csv

The canvas: x axis f1_free.d_gcmc_vs_random (dimensionless), y axis f1_free.d_gcmc_vs_random (dimensionless). 14 points from data/f1_free.csv; one point is one row. 14 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
