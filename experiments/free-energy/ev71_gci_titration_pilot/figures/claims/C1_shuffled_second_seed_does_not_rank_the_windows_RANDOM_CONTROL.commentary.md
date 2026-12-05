# C1_shuffled_second_seed_does_not_rank_the_windows_RANDOM_CONTROL

RANDOM CONTROL for S1. The second-seed column permuted across windows with a fixed seed keeps its values and tie structure and breaks the pairing, so the correlation should be near zero.

spearman r = -0.031, 95% CI [-0.365, +0.319] over 36 window(s), p = 0.85, R² = 0.001 (on ranks); claimed n/a: AGREES. the 95% CI [-0.365, 0.319] for r = -0.031, resampling 36 window(s) lies within the claimed range [-0.6, 0.6]

System ev71_gci_titration_pilot; 36 rows, level test_case; data seed_windows: data/seed_windows.csv

The canvas: x axis seed_windows.tail_mean_n_s1 (waters), y axis seed_windows.tail_mean_n_s2_shuffled (waters). 36 points from data/seed_windows.csv; one point is one row. 36 window(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in waters. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
