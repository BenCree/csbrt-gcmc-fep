# P3_gcmc_precision_exceeds_the_base_rate

HYPOTHESIS (not blind). Among sites GCMC rates 0.5 or more, the share that MD keeps occupied exceeds the share among all candidate sites, in more than half the receptors (precision above base rate).

sign_test = 0.8889, 95% CI [0.6667, 1] over 9 receptor(s); claimed range [0.5, 1]: AGREES. the 95% CI [0.6667, 1] for sign_test = 0.8889 (8 of 9 receptor(s) are the event, exact two-sided binomial p = 0.0391 against 0.5), resampling 9 receptor(s) lies within the claimed range [0.5, 1]

System gcmc_md_classification; 15 rows, level reference; data cls: data/classification.csv

The canvas: x axis cls.d_prec_vs_base (dimensionless), y axis cls.d_prec_vs_base (dimensionless). 15 points from data/classification.csv; one point is one row. 15 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
