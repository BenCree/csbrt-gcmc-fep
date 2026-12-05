# M1_spread_weights_beat_permuted_weights_on_spearman_EXPLORATORY

EXPLORATORY. The share of 1000 permutations per fold whose shuffled variances change Spearman at least as much as the real ones.

fraction = 0.5623, 95% CI [0.5453, 0.578] over 1000 draw(s); claimed range [0, 0.05]: REFUTED. the 95% CI [0.5453, 0.578] for fraction = 0.5623, resampling 1000 draw(s) lies OUTSIDE the claimed range [0, 0.05]

System fep_spread_weighted_fit_exploratory; 3000 rows, level reference; data permutation_draws: data/permutation_draws.csv

The canvas: x axis permutation_draws.beats_spearman (1), y axis permutation_draws.beats_spearman (1). 3000 points from data/permutation_draws.csv; one point is one row. 1000 draw(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the draw on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.05; estimate at 0.562333. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
