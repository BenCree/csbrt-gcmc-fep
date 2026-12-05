# R1_random_removal_does_not_improve_spearman_on_average_CONTROL

RANDOM CONTROL. Removing edges at random, with the evaluation ligands kept connected, should not raise Spearman on average.

mean = -0.1267, 95% CI [-0.1488, -0.106] over 529 draw(s); claimed range [-inf, 0.05]: AGREES. the 95% CI [-0.1488, -0.106] for mean = -0.1267, resampling 529 draw(s) lies within the claimed range [-inf, 0.05]

System fep_edge_filter_retrospective; 583 rows, level reference; data random_draws: data/random_draws.csv

The canvas: x axis random_draws.delta_spearman (1), y axis random_draws.delta_spearman (1). 583 points from data/random_draws.csv; one point is one row. 529 draw(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the draw on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed upper bound at 0.05; estimate at -0.12674. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
