# ASSAY_PANEL_STRUCTURE_RESOLUTION

Template crystallographic resolution check over the 16 staged slots referencing deposited RCSB PDB 7DLI (2.20 A) and 7V8Z (1.95 A) from pdb_only_structures_18.csv.

mean = 2.075, 95% CI [2.013, 2.138] over 16 assay_slot_id(s); claimed range [1.8, 2.5]: AGREES. the 95% CI [2.013, 2.138] for mean = 2.075, resampling 16 assay_slot_id(s) lies within the claimed range [1.8, 2.5]

System cry1_cry2_circadian_assay_prereg; 16 rows, level reference; data assay_panel_16: data/assay_panel_16.csv

The canvas: x axis assay_panel_16.structure_resolution_A (0.1 nm), y axis assay_panel_16.structure_resolution_A (0.1 nm). 16 points from data/assay_panel_16.csv; one point is one row. 16 assay_slot_id(s), one colour per assay_slot_id, each named in the key (matplotlib tab20). The value is spread over the assay_slot_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 1.8; claimed upper bound at 2.5; estimate at 2.075. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
