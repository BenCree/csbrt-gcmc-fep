# K1_zero_spread_is_the_baseline_KNOWN_ANSWER

KNOWN ANSWER. With zero between-replicate variance the weights are the baseline, so the change is exactly 0.

mean = 0, 95% CI [0, 0] over 3 fold(s); claimed 0: AGREES. claimed 0.0 lies within the 95% CI [0, 0] for mean = 0, resampling 3 fold(s)

System fep_spread_weighted_fit_exploratory; 3 rows, level reference; data spread_folds: data/spread_folds.csv

The canvas: x axis spread_folds.null_delta_spearman (1), y axis spread_folds.null_delta_spearman (1). 3 points from data/spread_folds.csv; one point is one row. 3 fold(s), one colour per fold, each named in the key (matplotlib tab20). The value is spread over the fold on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed at 0; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
