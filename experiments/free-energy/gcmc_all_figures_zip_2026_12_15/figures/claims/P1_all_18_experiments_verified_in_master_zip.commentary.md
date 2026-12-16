# P1_all_18_experiments_verified_in_master_zip

All 18 GCMC paper and defense experiments pass canonical figure validation and zip readback.

binomial_count = 1, 95% CI [0.8147, 1] over 18 experiment_id(s); claimed range [0.75, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.8147, 1] for the share = 1 (18 of 18 experiment_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 7.63e-06 against 0.5), 18 independent experiment_id(s), nothing resampled lies within the claimed range [0.75, 1]

System gcmc_all_figures_zip_2026_12_15; 18 rows, level test_case; data experiment_inventory: data/experiment_inventory.csv

The canvas: x axis experiment_inventory.zip_verified_ok (1), y axis experiment_inventory.zip_verified_ok (1). 18 points from data/experiment_inventory.csv; one point is one row. 18 experiment_id(s), one colour per experiment_id, each named in the key (matplotlib tab20). The value is spread over the experiment_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.75; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
