# K2_the_four_cells_sum_to_the_number_of_sites

KNOWN ANSWER by construction: TP + FP + FN + TN equals the candidate-site count in every receptor.

sign_test = 1, 95% CI [1, 1] over 15 receptor(s); claimed 1: AGREES. claimed 1.0 lies within the 95% CI [1, 1] for sign_test = 1 (15 of 15 receptor(s) are the event, exact two-sided binomial p = 6.1e-05 against 0.5), resampling 15 receptor(s)

System gcmc_md_classification; 15 rows, level reference; data cls: data/classification.csv

The canvas: x axis cls.cells_sum_ok (dimensionless), y axis cls.cells_sum_ok (dimensionless). 15 points from data/classification.csv; one point is one row. 15 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
