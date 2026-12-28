# P58_HOL_P1_gcmc_beats_plain_md_f1_sign_test

PRIMARY PREDICTION: Holo grand-canonical water placement achieves higher 1.4 A one-to-one Hungarian F1 than matched plain NPT molecular dynamics in more than half of non-tied PLA15 holo receptors.

sign_test = 0.6364, 95% CI [0.3636, 0.9091] over 11 receptor(s); claimed range [0.5, 1]: UNVERIFIABLE. the 95% CI [0.3636, 0.9091] for sign_test = 0.6364 (7 of 11 receptor(s) are the event, exact two-sided binomial p = 0.549 against 0.5), resampling 11 receptor(s) straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on

System gcmc_placement_holo; 12 rows, level reference; data holo_f1_per_receptor: data/holo_f1_per_receptor.csv

The canvas: x axis holo_f1_per_receptor.d_gcmc_minus_md_1p4A (1), y axis holo_f1_per_receptor.d_gcmc_minus_md_1p4A (1). 12 points from data/holo_f1_per_receptor.csv; one point is one row. 12 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The value is spread over the receptor on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 0.636364. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
