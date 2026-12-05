# GD_P2_every_slide_number_came_from_a_token

PREDICTION: every digit-bearing word across all slides comes from a resolved token or an allowed identifier or phrase.

fraction = 1, 95% CI [1, 1] over 13 slide_id(s); claimed range [1, 1]: AGREES. the 95% CI [1, 1] for fraction = 1, resampling 13 slide_id(s) lies within the claimed range [1, 1]

System gcmc_fep_deck; 152 rows, level test_case; data numbers: data/numbers.csv

The canvas: x axis numbers.from_token (dimensionless), y axis numbers.from_token (dimensionless). 152 points from data/numbers.csv; one point is one row. 13 slide_id(s), one colour per slide_id, each named in the key (matplotlib tab20). The value is spread over the slide_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 1; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
