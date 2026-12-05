# RCW_sign_flipped_window_reduction_centres_on_zero_RANDOM_CONTROL

RANDOM CONTROL for W1. The same eight reductions with a fixed alternating sign. 0.0 should lie inside the interval; if it does not, one or two edges dominate the mean and W1 reads that edge, not the window count.

mean = 0.2378, 95% CI [-0.8065, 1.023] over 8 edge(s); claimed 0: AGREES. claimed 0.0 lies within the 95% CI [-0.8065, 1.023] for mean = 0.2378, resampling 8 edge(s)

System ev71_outlier_edge_diagnostic; 8 rows, level reference; data windows: data/windows.csv

The canvas: x axis windows.reduction_sign_flipped (kcal/mol), y axis windows.reduction_sign_flipped (kcal/mol). 8 points from data/windows.csv; one point is one row. 8 edge(s), one colour per edge, each named in the key (matplotlib tab20). The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed at 0; estimate at 0.2378. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
