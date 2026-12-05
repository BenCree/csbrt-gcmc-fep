# S1_two_seeds_rank_the_windows_alike

Two seeds of one titration should order the 36 windows almost identically, because the curve spans 0 to about 2 waters and seed noise should be small beside that. Below 0.9 means the per-window occupancy is not reproducible enough to integrate.

spearman r = +0.827, 95% CI [+0.650, +0.921] over 36 window(s), p < 0.0005, R² = 0.683 (on ranks); claimed n/a: UNVERIFIABLE. the 95% CI [0.650, 0.921] for r = 0.827, resampling 36 window(s) straddles a bound of the claimed range [0.9, 1]; the data cannot tell which side the value is on

System ev71_gci_titration_pilot; 36 rows, level test_case; data seed_windows: data/seed_windows.csv

The canvas: x axis seed_windows.tail_mean_n_s1 (waters), y axis seed_windows.tail_mean_n_s2 (waters). 36 points from data/seed_windows.csv; one point is one row. 36 window(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in waters. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
