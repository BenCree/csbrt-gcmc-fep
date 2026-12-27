# RANDOM_GAUSSIAN_NULL_CONTROL

RANDOM CONTROL: Uninformative standard-normal draw from random.Random(20261227).gauss(0, 1) across 24 rows checking that the mean stays inside [-0.75, 0.75].

mean = 0.3093, 95% CI [-0.0898, 0.6777] over 24 null_id(s); claimed range [-0.75, 0.75]: AGREES. the 95% CI [-0.0898, 0.6777] for mean = 0.3093, resampling 24 null_id(s) lies within the claimed range [-0.75, 0.75]

System cry1_cry2_circadian_assay_prereg; 24 rows, level test_case; data random_null_24: data/random_null_24.csv

The canvas: x axis random_null_24.gaussian_null (1), y axis random_null_24.gaussian_null (1). 24 points from data/random_null_24.csv; one point is one row. 24 null_id(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the null_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -0.75; claimed upper bound at 0.75; estimate at 0.309318. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
