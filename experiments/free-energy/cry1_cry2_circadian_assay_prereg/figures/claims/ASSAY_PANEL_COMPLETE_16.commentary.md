# ASSAY_PANEL_COMPLETE_16

Pre-registered staging completeness guard: all 16 unique compound-isoform slots (8 CRY1 + 8 CRY2) must pass verified RCSB PDB, non-quarantine, unique blinded ID, matched isoform, paired control, and assigned wet-lab assay protocol checks before compound ordering.

binomial_count = 1, 95% CI [0.7941, 1] over 16 assay_slot_id(s); claimed range [0.75, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7941, 1] for the share = 1 (16 of 16 assay_slot_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 3.05e-05 against 0.5), 16 independent assay_slot_id(s), nothing resampled lies within the claimed range [0.75, 1]

System cry1_cry2_circadian_assay_prereg; 16 rows, level reference; data assay_panel_16: data/assay_panel_16.csv

The canvas: x axis assay_panel_16.slot_complete_ok (1), y axis assay_panel_16.slot_complete_ok (1). 16 points from data/assay_panel_16.csv; one point is one row. 16 assay_slot_id(s), one colour per assay_slot_id, each named in the key (matplotlib tab20). The value is spread over the assay_slot_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.75; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
