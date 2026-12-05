# W2_more_windows_narrow_the_range_on_most_edges

PREDICTION, the same as W1 counted rather than averaged, so one large edge cannot carry it: on most of the 8 edges the range is narrower with 21 windows.

sign_test = 0.75, 95% CI [0.5, 1] over 8 edge(s); claimed range [0.5, 1]: AGREES. the 95% CI [0.5, 1] for sign_test = 0.75 (6 of 8 edge(s) are the event, exact two-sided binomial p = 0.289 against 0.5), resampling 8 edge(s) lies within the claimed range [0.5, 1]

System ev71_outlier_edge_diagnostic; 8 rows, level reference; data windows: data/windows.csv

The canvas: x axis windows.range_reduction_kcal_mol (kcal/mol), y axis windows.range_reduction_kcal_mol (kcal/mol). 8 points from data/windows.csv; one point is one row. 8 edge(s), one colour per edge, each named in the key (matplotlib tab20). The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 0.75. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
