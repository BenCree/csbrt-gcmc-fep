# P2_mean_mcc_is_positive

HYPOTHESIS (not blind). The mean Matthews correlation of the GCMC prediction with the MD label is at least 0.1 over receptors.

mean = 0.1745, 95% CI [0.07931, 0.2802] over 15 receptor(s); claimed range [0.1, 1]: UNVERIFIABLE. the 95% CI [0.07931, 0.2802] for mean = 0.1745, resampling 15 receptor(s) straddles a bound of the claimed range [0.1, 1]; the data cannot tell which side the value is on

System gcmc_md_classification; 15 rows, level reference; data cls: data/classification.csv

The canvas: x axis cls.mcc (dimensionless), y axis cls.mcc (dimensionless). 15 points from data/classification.csv; one point is one row. 15 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
