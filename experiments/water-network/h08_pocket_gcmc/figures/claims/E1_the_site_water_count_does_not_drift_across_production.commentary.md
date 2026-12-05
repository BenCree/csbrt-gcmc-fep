# E1_the_site_water_count_does_not_drift_across_production

THE HEADLINE CLAIM FOR THE EV-A71 ARM. If the pocket has equilibrated, the mean water count of a block does not depend on when in the production period that block sits, so the rank correlation between block position and block mean is zero.

spearman r = +0.195, 95% CI [-0.290, +0.593] over 20 block(s), p = 0.41, R² = 0.038 (on ranks); claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [-0.290, 0.593] for r = 0.195, resampling 20 block(s)

System h08_pocket_gcmc; 20 rows, level reference; data blocks_ev71: data/blocks_ev71_x7259a.csv

The canvas: x axis blocks_ev71.block_index (1), y axis blocks_ev71.n_mean (1). 20 points from data/blocks_ev71_x7259a.csv; one point is one row. 20 block(s), one colour per block, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
