# E4_known_answer_the_published_occupancy_recomputes_from_the_per_frame_array

THE KNOWN ANSWER: the same quantity computed two ways, which must agree exactly. A site's occupancy is by definition the fraction of production frames in which it held a water.

mean = 0, 95% CI [0, 0] over 7 site(s); claimed range [0, 1e-06]: AGREES. the 95% CI [0, 0] for mean = 0, resampling 7 site(s) lies within the claimed range [0, 1e-06]

System h08_pocket_gcmc; 7 rows, level test_case; data known_ev71: data/known_answer_ev71.csv

The canvas: x axis known_ev71.absolute_difference (1), y axis known_ev71.absolute_difference (1). 7 points from data/known_answer_ev71.csv; one point is one row. 7 site(s), one colour per site, each named in the key (matplotlib tab20). The value is spread over the site on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 1e-06; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
