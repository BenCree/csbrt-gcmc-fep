# WLP_BUNDLE_P1b_paper_deck_and_data_zip_verifies_2026-12-23

DATED REPLACEMENT (2026-12-23): All 10 compiled deliverable checks, including the 22-slide deck and 35-experiment data bundle ZIP under 49 MB (10 of 10 gives exact Clopper-Pearson [0.692, 1.0]), pass CRC, byte-parity, and non-PDB exclusion.

binomial_count = 1, 95% CI [0.6915, 1] over 10 record_id(s); claimed range [0.5, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6915, 1] for the share = 1 (10 of 10 record_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00195 against 0.5), 10 independent record_id(s), nothing resampled lies within the claimed range [0.5, 1]

System cry1_cry2_water_lead_paper; 10 rows, level test_case; data bundle_checks: data/bundle_checks.csv

The canvas: x axis bundle_checks.bundle_ok (dimensionless), y axis bundle_checks.bundle_ok (dimensionless). 10 points from data/bundle_checks.csv; one point is one row. 10 record_id(s), one colour per record_id, each named in the key (matplotlib tab20). The value is spread over the record_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
