# WLD_BP_P1d_all_21_blueprint_slides_meet_riken_and_ste_rules_2026-12-22

DATED REPLACEMENT (2026-12-22): All 21 blueprint slides (s01 to s21, adding Trp399 Ramachandran, rotamer, and single-isoform energetics slide; 21/21 gives exact Clopper-Pearson [0.839, 1.0]) satisfy token resolution, RIKEN template geometry, and the 25-word ASD-STE100 sentence cap.

binomial_count = 1, 95% CI [0.8389, 1] over 21 slide_id(s); claimed range [0.8, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.8389, 1] for the share = 1 (21 of 21 slide_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 9.54e-07 against 0.5), 21 independent slide_id(s), nothing resampled lies within the claimed range [0.8, 1]

System cry1_cry2_water_lead_deck; 21 rows, level test_case; data blueprint_slides_16: data/blueprint_slides_16.csv

The canvas: x axis blueprint_slides_16.blueprint_and_ste_ok (boolean), y axis blueprint_slides_16.blueprint_and_ste_ok (boolean). 21 points from data/blueprint_slides_16.csv; one point is one row. 21 slide_id(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the slide_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.8; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
