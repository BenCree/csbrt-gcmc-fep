# RC1_random_gaussian_does_not_track_figure_count_CONTROL

Random control: seeded Gaussian noise has null correlation with per-experiment figure count.

spearman r = -0.149, 95% CI [-0.571, +0.289] over 18 experiment_id(s), p = 0.55, R² = 0.022 (on ranks); claimed range [-0.65, 0.65]: AGREES. the 95% CI [-0.571, 0.289] for r = -0.149, resampling 18 experiment_id(s) lies within the claimed range [-0.65, 0.65]

System gcmc_all_figures_zip_2026_12_15; 18 rows, level test_case; data experiment_inventory: data/experiment_inventory.csv

The canvas: x axis experiment_inventory.random_gaussian (1), y axis experiment_inventory.n_figures (count). 18 points from data/experiment_inventory.csv; one point is one row. 18 experiment_id(s), one colour per experiment_id, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
