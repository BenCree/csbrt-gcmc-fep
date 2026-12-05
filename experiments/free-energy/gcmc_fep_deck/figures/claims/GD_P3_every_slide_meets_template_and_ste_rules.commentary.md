# GD_P3_every_slide_meets_template_and_ste_rules

PREDICTION: all 10 slides satisfy the RIKEN template layout, text-box fit and ASD-STE100 sentences of at most 25 words.

binomial_count = 1, 95% CI [0.7529, 1] over 13 slide_id(s); claimed range [0.5, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7529, 1] for the share = 1 (13 of 13 slide_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.000244 against 0.5), 13 independent slide_id(s), nothing resampled lies within the claimed range [0.5, 1]

System gcmc_fep_deck; 13 rows, level test_case; data slides: data/slides.csv

The canvas: x axis slides.layout_and_ste_ok (dimensionless), y axis slides.layout_and_ste_ok (dimensionless). 13 points from data/slides.csv; one point is one row. 13 slide_id(s), one colour per slide_id, each named in the key (matplotlib tab20). The value is spread over the slide_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
