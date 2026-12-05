# C6_shuffled_pairing_does_not_reproduce

THE RANDOM CONTROL for C5. The same comparison after rotating the computed values by one position, a fixed derangement with no RNG.

binomial_count = 0, 95% CI [0, 0.218] over 15 doc_value(s); claimed range [0, 0.3]: AGREES. the exact 95% Clopper-Pearson CI [0, 0.218] for the share = 0 (0 of 15 doc_value(s) pass, 0 dropped as missing; exact two-sided binomial p = 6.1e-05 against 0.5), 15 independent doc_value(s), nothing resampled lies within the claimed range [0, 0.3]

System gcmc_fep_scatter; 15 rows, level real; data doc_check: data/doc_check.csv

The canvas: x axis doc_check.matches_doc_shuffled (1), y axis doc_check.matches_doc_shuffled (1). 15 points from data/doc_check.csv; one point is one row. 15 doc_value(s), one colour per doc_value, each named in the key (matplotlib tab20). The value is spread over the doc_value on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.3; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
