# P58_HOL_P2_gcmc_beats_random_accessible_f1_sign_test

PREDICTION: Holo grand-canonical water placement exceeds the mean F1 of 200 uniform random draws in the protein-and-ligand accessible volume (>= 2.6 A clearance) in more than half of scored receptors.

sign_test = 0.8333, 95% CI [0.5833, 1] over 12 receptor(s); claimed range [0.5, 1]: AGREES. the 95% CI [0.5833, 1] for sign_test = 0.8333 (10 of 12 receptor(s) are the event, exact two-sided binomial p = 0.0386 against 0.5), resampling 12 receptor(s) lies within the claimed range [0.5, 1]

System gcmc_placement_holo; 12 rows, level reference; data holo_f1_per_receptor: data/holo_f1_per_receptor.csv

The canvas: x axis holo_f1_per_receptor.d_gcmc_minus_random_1p4A (1), y axis holo_f1_per_receptor.d_gcmc_minus_random_1p4A (1). 12 points from data/holo_f1_per_receptor.csv; one point is one row. 12 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The value is spread over the receptor on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 0.833333. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
