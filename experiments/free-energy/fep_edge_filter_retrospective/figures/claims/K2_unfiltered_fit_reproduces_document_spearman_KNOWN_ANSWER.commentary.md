# K2_unfiltered_fit_reproduces_document_spearman_KNOWN_ANSWER

KNOWN ANSWER. FEP_SCATTER_DIAGNOSIS.md quotes the unfiltered network Spearman per replicate to three decimals (0.696, -0.061, 0.042).

mean = 0.000186, 95% CI [0.00015, 0.000252] over 3 replicate(s); claimed range [0, 0.001]: AGREES. the 95% CI [0.0001496, 0.0002522] for mean = 0.0001857, resampling 3 replicate(s) lies within the claimed range [0, 0.001]

System fep_edge_filter_retrospective; 3 rows, level reference; data known_answer: data/known_answer.csv

The canvas: x axis known_answer.abs_diff_to_document (1), y axis known_answer.abs_diff_to_document (1). 3 points from data/known_answer.csv; one point is one row. 3 replicate(s), one colour per replicate, each named in the key (matplotlib tab20). The value is spread over the replicate on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.001; estimate at 0.000186. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
