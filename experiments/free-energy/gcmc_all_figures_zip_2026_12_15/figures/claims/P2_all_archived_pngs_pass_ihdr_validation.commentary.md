# P2_all_archived_pngs_pass_ihdr_validation

Every canonical and annotated PNG archived in the master zip passes PNG signature and IHDR validation.

binomial_count = 1, 95% CI [0.9936, 1] over 577 png_id(s); claimed range [0.95, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.9936, 1] for the share = 1 (577 of 577 png_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 4.04e-174 against 0.5), 577 independent png_id(s), nothing resampled lies within the claimed range [0.95, 1]

System gcmc_all_figures_zip_2026_12_15; 577 rows, level test_case; data png_members_audit: data/png_members_audit.csv

The canvas: x axis png_members_audit.ihdr_valid (1), y axis png_members_audit.ihdr_valid (1). 577 points from data/png_members_audit.csv; one point is one row. 577 png_id(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the png_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.95; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
