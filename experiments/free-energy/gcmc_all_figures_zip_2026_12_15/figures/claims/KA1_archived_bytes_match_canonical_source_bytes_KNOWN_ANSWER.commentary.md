# KA1_archived_bytes_match_canonical_source_bytes_KNOWN_ANSWER

Known-answer check: uncompressed canonical bytes inside the zip equal source figure bytes on disk across all 18 experiments.

spearman r = +1.000, 95% CI [+1.000, +1.000] over 18 experiment_id(s), p < 0.0005, R² = 1.000 (on ranks); claimed range [0.9999, 1]: AGREES. the 95% CI [1.000, 1.000] for r = 1.000, resampling 18 experiment_id(s) lies within the claimed range [0.9999, 1]

System gcmc_all_figures_zip_2026_12_15; 18 rows, level test_case; data experiment_inventory: data/experiment_inventory.csv

The canvas: x axis experiment_inventory.canonical_bytes (bytes), y axis experiment_inventory.archived_bytes (bytes). 18 points from data/experiment_inventory.csv; one point is one row. 18 experiment_id(s), one colour per experiment_id, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in bytes. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
