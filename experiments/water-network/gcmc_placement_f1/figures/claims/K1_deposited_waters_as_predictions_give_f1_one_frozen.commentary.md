# K1_deposited_waters_as_predictions_give_f1_one_frozen

KNOWN ANSWER. The scorer applied to the deposited waters themselves must give TP = n, FP = FN = 0, F1 = 1 in every receptor.

mean = 1, 95% CI [1, 1] over 7 receptor(s); claimed 1: AGREES. claimed 1.0 lies within the 95% CI [1, 1] for mean = 1, resampling 7 receptor(s)

System gcmc_placement_f1; 7 rows, level reference; data f1_frozen: data/f1_frozen.csv

The canvas: x axis f1_frozen.f1_known (dimensionless), y axis f1_frozen.f1_known (dimensionless). 7 points from data/f1_frozen.csv; one point is one row. 7 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
