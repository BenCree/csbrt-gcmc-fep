# STD1_png_count_tracks_total_figure_count_STANDARD

Standard baseline: PNG count tracks total canonical figure count across the 18 experiments.

spearman r = +1.000, 95% CI [+1.000, +1.000] over 18 experiment_id(s), p < 0.0005, R² = 1.000 (on ranks); claimed range [0.85, 1]: AGREES. the 95% CI [1.000, 1.000] for r = 1.000, resampling 18 experiment_id(s) lies within the claimed range [0.85, 1]

System gcmc_all_figures_zip_2026_12_15; 18 rows, level test_case; data experiment_inventory: data/experiment_inventory.csv

The canvas: x axis experiment_inventory.n_pngs (count), y axis experiment_inventory.n_figures (count). 18 points from data/experiment_inventory.csv; one point is one row. 18 experiment_id(s), one colour per experiment_id, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in count. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
