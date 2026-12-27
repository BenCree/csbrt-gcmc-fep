# ASSAY_PANEL_ISOFORM_BALANCE

Guard 6 cohort balance check: equal representation of CRY1 (cry1_7dli) and CRY2 (cry2_7v8z) across 16 assay slots yields 8/16 CRY2 clearing N >= 8 per isoform.

binomial_count = 0.5, 95% CI [0.2465, 0.7535] over 16 assay_slot_id(s); claimed 0.5: AGREES. claimed 0.5 lies within the exact 95% Clopper-Pearson CI [0.2465, 0.7535] for the share = 0.5 (8 of 16 assay_slot_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 1 against 0.5), 16 independent assay_slot_id(s), nothing resampled

System cry1_cry2_circadian_assay_prereg; 16 rows, level reference; data assay_panel_16: data/assay_panel_16.csv

The canvas: x axis assay_panel_16.is_cry2 (1), y axis assay_panel_16.is_cry2 (1). 16 points from data/assay_panel_16.csv; one point is one row. 16 assay_slot_id(s), one colour per assay_slot_id, each named in the key (matplotlib tab20). The value is spread over the assay_slot_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed at 0.5; estimate at 0.5. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
