# GP_P3_most_sections_fit_their_budget

PREDICTION: at least three quarters of the counted sections are within their word budget. Section budgets are warnings; the total of 10,000 and the Abstract of 300 are hard limits checked by the build.

fraction = 1, 95% CI [1, 1] over 10 section(s); claimed range [0.75, 1]: AGREES. the 95% CI [1, 1] for fraction = 1, resampling 10 section(s) lies within the claimed range [0.75, 1]

System gcmc_fep_paper; 10 rows, level test_case; data sections: data/sections.csv

The canvas: x axis sections.within (dimensionless), y axis sections.within (dimensionless). 10 points from data/sections.csv; one point is one row. 10 section(s), one colour per section, each named in the key (matplotlib tab20). The value is spread over the section on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.75; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
