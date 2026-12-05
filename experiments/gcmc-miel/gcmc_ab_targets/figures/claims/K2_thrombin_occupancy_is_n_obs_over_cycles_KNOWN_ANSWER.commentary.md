# K2_thrombin_occupancy_is_n_obs_over_cycles_KNOWN_ANSWER

KNOWN ANSWER, the same quantity two ways: the occupancy column gcmc_apo.py wrote, against n_obs divided by the n_prod_cycles in the run's own timing.json. It must be 1.0 because occupancy IS that ratio, and it is here because the two numbers come from two different files that the analysis has to join.

spearman r = +1.000, 95% CI [+1.000, +1.000] over 131 site(s), p < 0.0005, R² = 1.000 (on ranks); claimed +1.00: AGREES. claimed 1.0 lies within the 95% CI [1.000, 1.000] for r = 1.000, resampling 131 site(s)

System gcmc_ab_targets; 131 rows, level reference; data sites_thrombin: data/gcmc_sites_thrombin.csv

The canvas: x axis sites_thrombin.occupancy (1), y axis sites_thrombin.occupancy_from_receipt (1). 131 points from data/gcmc_sites_thrombin.csv; one point is one row. 131 site(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
