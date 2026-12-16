# KA3_ten_clean_figure_fixtures_accepted_KNOWN_ANSWER

Known-answer check: 10 of 10 clean synthetic experiment fixtures pass claimcheck.figures_zip.

binomial_count = 1, 95% CI [0.6915, 1] over 10 fixture_id(s); claimed range [0.65, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6915, 1] for the share = 1 (10 of 10 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00195 against 0.5), 10 independent fixture_id(s), nothing resampled lies within the claimed range [0.65, 1]

System gcmc_all_figures_zip_2026_12_15; 10 rows, level toy; data clean_fixtures_10: data/clean_fixtures_10.csv

The canvas: x axis clean_fixtures_10.accepted (1), y axis clean_fixtures_10.accepted (1). 10 points from data/clean_fixtures_10.csv; one point is one row. 10 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.65; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
