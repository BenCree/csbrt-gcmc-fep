# FT1_ten_planted_defects_refused_CONTROL

Planted-defect control: zero of 10 zero-figure, missing-declared, corrupt-PNG, or corrupt-CRC fixtures pass verification.

binomial_count = 0, 95% CI [0, 0.3085] over 10 defect_id(s); claimed range [0, 0.35]: AGREES. the exact 95% Clopper-Pearson CI [0, 0.3085] for the share = 0 (0 of 10 defect_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00195 against 0.5), 10 independent defect_id(s), nothing resampled lies within the claimed range [0, 0.35]

System gcmc_all_figures_zip_2026_12_15; 10 rows, level toy; data planted_corrupt_10: data/planted_corrupt_10.csv

The canvas: x axis planted_corrupt_10.accepted (1), y axis planted_corrupt_10.accepted (1). 10 points from data/planted_corrupt_10.csv; one point is one row. 10 defect_id(s), one colour per defect_id, each named in the key (matplotlib tab20). The value is spread over the defect_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.35; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
