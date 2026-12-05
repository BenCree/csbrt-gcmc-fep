# K1_md_labels_as_predictions_give_f1_one

KNOWN ANSWER. The scorer applied to the MD labels as predictions must give F1 = 1 in every receptor; otherwise the counting is broken.

mean = 1, 95% CI [1, 1] over 9 receptor(s); claimed 1: AGREES. claimed 1.0 lies within the 95% CI [1, 1] for mean = 1, resampling 9 receptor(s)

System gcmc_md_classification; 9 rows (6 dropped), level reference; data cls: data/classification.csv

The canvas: x axis cls.f1_known (dimensionless), y axis cls.f1_known (dimensionless). 9 points from data/classification.csv; one point is one row. 9 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
