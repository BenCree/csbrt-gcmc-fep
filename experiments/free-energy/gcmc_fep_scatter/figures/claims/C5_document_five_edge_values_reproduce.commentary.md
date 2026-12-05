# C5_document_five_edge_values_reproduce

THE KNOWN ANSWER for the whole experiment. The fifteen per-replicate values of FEP_SCATTER_DIAGNOSIS.md lines 38 to 42 are the same numbers as the run records', so all fifteen must match to within 0.005 kcal/mol, half the last printed digit.

binomial_count = 1, 95% CI [0.782, 1] over 15 doc_value(s); claimed range [0.75, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.782, 1] for the share = 1 (15 of 15 doc_value(s) pass, 0 dropped as missing; exact two-sided binomial p = 6.1e-05 against 0.5), 15 independent doc_value(s), nothing resampled lies within the claimed range [0.75, 1]

System gcmc_fep_scatter; 15 rows, level real; data doc_check: data/doc_check.csv

The canvas: x axis doc_check.matches_doc (1), y axis doc_check.matches_doc (1). 15 points from data/doc_check.csv; one point is one row. 15 doc_value(s), one colour per doc_value, each named in the key (matplotlib tab20). The value is spread over the doc_value on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.75; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
