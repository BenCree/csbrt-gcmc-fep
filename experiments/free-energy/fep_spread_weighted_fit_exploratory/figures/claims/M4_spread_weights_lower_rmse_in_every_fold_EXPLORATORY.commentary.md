# M4_spread_weights_lower_rmse_in_every_fold_EXPLORATORY

EXPLORATORY, AND EXPECTED UNVERIFIABLE for the reason in M3.

binomial_count = 0.6667, 95% CI [0.0943, 0.9916] over 3 fold(s); claimed range [0.5, 1]: UNVERIFIABLE. the exact 95% Clopper-Pearson CI [0.0943, 0.9916] for the share = 0.6667 (2 of 3 fold(s) pass, 0 dropped as missing; exact two-sided binomial p = 1 against 0.5), 3 independent fold(s), nothing resampled straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on

System fep_spread_weighted_fit_exploratory; 3 rows, level reference; data spread_folds: data/spread_folds.csv

The canvas: x axis spread_folds.rmse_improved (1), y axis spread_folds.rmse_improved (1). 3 points from data/spread_folds.csv; one point is one row. 3 fold(s), one colour per fold, each named in the key (matplotlib tab20). The value is spread over the fold on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 0.666667. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
