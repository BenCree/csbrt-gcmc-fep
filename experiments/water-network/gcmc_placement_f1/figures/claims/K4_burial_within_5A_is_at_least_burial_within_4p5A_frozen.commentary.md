# K4_burial_within_5A_is_at_least_burial_within_4p5A_frozen

KNOWN ANSWER by construction: a larger radius cannot count fewer atoms. All deposited waters must satisfy it; a violation means the two burial columns are not computed from the same atoms.

sign_test = 1, 95% CI [1, 1] over 7 receptor(s); claimed 1: AGREES. claimed 1.0 lies within the 95% CI [1, 1] for sign_test = 1 (7 of 7 receptor(s) are the event, exact two-sided binomial p = 0.0156 against 0.5), resampling 7 receptor(s)

System gcmc_placement_f1; 34 rows, level reference; data bw_frozen: data/burial_waters_frozen.csv

The canvas: x axis bw_frozen.burial_5p0_ge_4p5 (dimensionless), y axis bw_frozen.burial_5p0_ge_4p5 (dimensionless). 34 points from data/burial_waters_frozen.csv; one point is one row. 7 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
