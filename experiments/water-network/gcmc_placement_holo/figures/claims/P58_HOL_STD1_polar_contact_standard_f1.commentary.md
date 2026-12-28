# P58_HOL_STD1_polar_contact_standard_f1

STANDARD COMPARISON: Holo grand-canonical water placement exceeds the ligand-aware greedy polar-contact standard (2.5 to 3.3 A protein N/O contacts with >= 2.6 A protein and ligand clearance) in more than half of non-tied receptors.

sign_test = 0.9, 95% CI [0.7, 1] over 10 receptor(s); claimed range [0.5, 1]: AGREES. the 95% CI [0.7, 1] for sign_test = 0.9 (9 of 10 receptor(s) are the event, exact two-sided binomial p = 0.0215 against 0.5), resampling 10 receptor(s) lies within the claimed range [0.5, 1]

System gcmc_placement_holo; 12 rows, level reference; data holo_f1_per_receptor: data/holo_f1_per_receptor.csv

The canvas: x axis holo_f1_per_receptor.d_gcmc_minus_polar_std_1p4A (1), y axis holo_f1_per_receptor.d_gcmc_minus_polar_std_1p4A (1). 12 points from data/holo_f1_per_receptor.csv; one point is one row. 12 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). The value is spread over the receptor on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 0.9. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
