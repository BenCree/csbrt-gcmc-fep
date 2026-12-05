# KA1_openfe_acceptance_check_refuses_corrupted_twin_KNOWN_ANSWER

KNOWN ANSWER. cluster/check_hsp90_openfe_run.py refuses all 8 planted defective OpenFE run receipts (missing seed_ledger, host_rng missing, wrong water_mode, non-neutral built system net charge, NaN ddG, mismatched frame digest, excessive mapped_core_rmsd, non-positive seed).

binomial_count = 1, 95% CI [0.6306, 1] over 8 fixture_id(s); claimed range [0.6, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6306, 1] for the share = 1 (8 of 8 fixture_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00781 against 0.5), 8 independent fixture_id(s), nothing resampled lies within the claimed range [0.6, 1]

System hsp90_3rlp_openfe; 8 rows, level test_case; data acceptance_corrupted: data/acceptance_corrupted.csv

The canvas: x axis acceptance_corrupted.refused (1), y axis acceptance_corrupted.refused (1). 8 points from data/acceptance_corrupted.csv; one point is one row. 8 fixture_id(s), one colour per fixture_id, each named in the key (matplotlib tab20). The value is spread over the fixture_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.6; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
