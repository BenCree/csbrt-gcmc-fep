# CLEAN_FIXTURES_PASS_KNOWN_ANSWER

KNOWN ANSWER: Eight clean token-bound figure snippets using dynamic bar arrays, f-string labels, matching literals, and aligned CRY1/CRY2 card rows must pass audit_figure_snippet with zero findings.

binomial_count = 1, 95% CI [0.6306, 1] over 8 fixture_id(s); claimed range [0.5, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture_id(s), nothing resampled lies within the claimed range [0.5, 1]

System cry1_cry2_deck_figure_token_parity; 8 rows, level toy; data clean_fig_fixtures_8: data/clean_fig_fixtures_8.csv

The canvas: x axis clean_fig_fixtures_8.accepted_ok (boolean), y axis clean_fig_fixtures_8.accepted_ok (boolean). 8 points from data/clean_fig_fixtures_8.csv; one point is one row. 8 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
