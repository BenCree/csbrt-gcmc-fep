# S2_seed_difference_is_centred_on_zero

The two sweeps differ only by seed, so the mean difference over windows should be zero. An interval outside 0.1 water either way would mean something other than the seed differs between the sweeps, and the comparison is not the null it is meant to be.

mean = -0.04033, 95% CI [-0.1719, 0.1062] over 36 window(s); claimed range [-0.1, 0.1]: UNVERIFIABLE. the 95% CI [-0.1719, 0.1062] for mean = -0.04033, resampling 36 window(s) straddles a bound of the claimed range [-0.1, 0.1]; the data cannot tell which side the value is on

System ev71_gci_titration_pilot; 36 rows, level test_case; data seed_windows: data/seed_windows.csv

The canvas: x axis seed_windows.diff_s2_minus_s1 (waters), y axis seed_windows.diff_s2_minus_s1 (waters). 36 points from data/seed_windows.csv; one point is one row. 36 window(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the window on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -0.1; claimed upper bound at 0.1; estimate at -0.040333. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
