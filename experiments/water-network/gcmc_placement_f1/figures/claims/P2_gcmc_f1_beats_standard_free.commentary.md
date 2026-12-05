# P2_gcmc_f1_beats_standard_free

PREDICTION. GCMC F1 exceeds the polar-contact standard's F1 in more than half the receptors, free run (ties count as neither).

sign_test = 0.7778, 95% CI [0.4444, 1] over 9 receptor(s); claimed range [0.5, 1]: UNVERIFIABLE. the 95% CI [0.4444, 1] for sign_test = 0.7778 (7 of 9 receptor(s) are the event, exact two-sided binomial p = 0.18 against 0.5), resampling 9 receptor(s) straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on

System gcmc_placement_f1; 14 rows, level reference; data f1_free: data/f1_free.csv

The canvas: x axis f1_free.d_gcmc_vs_std (dimensionless), y axis f1_free.d_gcmc_vs_std (dimensionless). 14 points from data/f1_free.csv; one point is one row. 14 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
