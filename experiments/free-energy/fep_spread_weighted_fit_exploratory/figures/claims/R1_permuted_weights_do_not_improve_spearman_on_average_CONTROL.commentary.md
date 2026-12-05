# R1_permuted_weights_do_not_improve_spearman_on_average_CONTROL

RANDOM CONTROL. Shuffling which edge carries which variance should not raise Spearman on average.

mean = 0.06147, 95% CI [0.05208, 0.07079] over 1000 draw(s); claimed range [-inf, 0.05]: REFUTED. the 95% CI [0.05208, 0.0708] for mean = 0.06147, resampling 1000 draw(s) lies OUTSIDE the claimed range [-inf, 0.05]

System fep_spread_weighted_fit_exploratory; 3000 rows, level reference; data permutation_draws: data/permutation_draws.csv

The canvas: x axis permutation_draws.delta_spearman (1), y axis permutation_draws.delta_spearman (1). 3000 points from data/permutation_draws.csv; one point is one row. 1000 draw(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the draw on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed upper bound at 0.05; estimate at 0.061466. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
