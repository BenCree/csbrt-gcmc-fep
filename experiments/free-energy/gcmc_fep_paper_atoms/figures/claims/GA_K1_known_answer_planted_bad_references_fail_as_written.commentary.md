# GA_K1_known_answer_planted_bad_references_fail_as_written

KNOWN ANSWER: a missing id, a bare prefix, a missing file, a wrong file, a wrong case, a trailing space, a non-JSON file and a directory each fail with their own reason. 8 of 8 gives an exact interval of [0.631, 1.0], which clears [0.5, 1.0]. Without it a resolver that matched everything would pass GA_P1.

binomial_count = 1, 95% CI [0.6306, 1] over 8 atom(s); claimed range [0.5, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 atom(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent atom(s), nothing resampled lies within the claimed range [0.5, 1]

System gcmc_fep_paper_atoms; 8 rows, level toy; data planted_bad: data/planted_bad_refs.csv

The canvas: x axis planted_bad.status_as_expected (dimensionless), y axis planted_bad.status_as_expected (dimensionless). 8 points from data/planted_bad_refs.csv; one point is one row. 8 atom(s), one colour per atom, each named in the key (matplotlib tab20). The value is spread over the atom on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
