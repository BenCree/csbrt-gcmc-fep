# DECK_TOKENS_PRESENT_OK

Primary deck token ledger cry1_cry2_water_lead_deck/results/tokens.tsv evaluated across all 21 content slides s02 to s22.

binomial_count = 1, 95% CI [0.8389, 1] over 21 slide_id(s); claimed range [0.8, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.8389, 1] for the share = 1 (21 of 21 slide_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 9.54e-07 against 0.5), 21 independent slide_id(s), nothing resampled lies within the claimed range [0.8, 1]

System cry1_cry2_deck_figure_token_parity; 21 rows, level real; data audit_all_21: data/audit_all_21.csv

The canvas: x axis audit_all_21.has_resolved_tokens (boolean), y axis audit_all_21.has_resolved_tokens (boolean). 21 points from data/audit_all_21.csv; one point is one row. 21 slide_id(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the slide_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.8; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
