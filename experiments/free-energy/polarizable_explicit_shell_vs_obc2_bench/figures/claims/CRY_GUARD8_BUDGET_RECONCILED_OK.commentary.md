# CRY_GUARD8_BUDGET_RECONCILED_OK

Guard-8 RTX 4090 GPU-hour ledger satisfies abs(gpu_hours - wall_seconds * gres_gpu / (3600 * k_packed)) < 1e-6 across all 18 deposited CRY1/CRY2 complexes.

binomial_count = 1, 95% CI [0.8147, 1] over 18 structure_id(s); claimed range [0.8, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.8147, 1] for the share = 1 (18 of 18 structure_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 7.63e-06 against 0.5), 18 independent structure_id(s), nothing resampled lies within the claimed range [0.8, 1]

System polarizable_explicit_shell_vs_obc2_bench; 18 rows, level reference; data cry_18_shells: data/cry_18_shells.csv

The canvas: x axis cry_18_shells.guard8_reconciled_ok (1), y axis cry_18_shells.guard8_reconciled_ok (1). 18 points from data/cry_18_shells.csv; one point is one row. 18 structure_id(s), one colour per structure_id, each named in the key (matplotlib tab20). The value is spread over the structure_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.8; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
