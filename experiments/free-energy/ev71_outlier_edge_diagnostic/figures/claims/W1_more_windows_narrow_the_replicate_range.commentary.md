# W1_more_windows_narrow_the_replicate_range

PREDICTION: going from 11 to 21 lambda windows (rex2 to rex-lambda21, same preparation code 8c5add16, same 5 ns per window, replica exchange in both) narrows the three-replicate range, so the mean reduction is positive. 8 edges. How the eight were chosen is not recorded; if they were chosen for being bad at 11 windows, part of any drop is regression to the mean.

mean = 0.7227, 95% CI [-0.07839, 1.549] over 8 edge(s); claimed range [0, inf]: UNVERIFIABLE. the 95% CI [-0.07839, 1.549] for mean = 0.7227, resampling 8 edge(s) straddles a bound of the claimed range [0, inf]; the data cannot tell which side the value is on

System ev71_outlier_edge_diagnostic; 8 rows, level reference; data windows: data/windows.csv

The canvas: x axis windows.range_reduction_kcal_mol (kcal/mol), y axis windows.range_reduction_kcal_mol (kcal/mol). 8 points from data/windows.csv; one point is one row. 8 edge(s), one colour per edge, each named in the key (matplotlib tab20). The value is spread over the edge on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; estimate at 0.7227. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
