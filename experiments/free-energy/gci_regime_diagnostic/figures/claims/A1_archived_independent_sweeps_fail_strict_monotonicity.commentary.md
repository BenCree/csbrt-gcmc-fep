# A1_archived_independent_sweeps_fail_strict_monotonicity

Audit of all 9 completed archived 4.0 A 36-window 5 ns GCI sweeps (ev71_seed1, ev71_seed2, cry1_an139, cry1_kl101_rep1..6). Tests whether independent 5 ns sweeps on multi-water CRY1 and EV-A71 pockets consistently suffer strict monotonicity inversions (at n = 9, 9/9 gives Clopper-Pearson [0.664, 1.0]).

binomial_count = 1, 95% CI [0.6637, 1] over 9 sweep_id(s); claimed range [0.65, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6637, 1] for the share = 1 (9 of 9 sweep_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00391 against 0.5), 9 independent sweep_id(s), nothing resampled lies within the claimed range [0.65, 1]

System gci_regime_diagnostic; 9 rows, level test_case; data archived_sweeps: data/archived_sweeps.csv

The canvas: x axis archived_sweeps.has_inversions (1), y axis archived_sweeps.has_inversions (1). 9 points from data/archived_sweeps.csv; one point is one row. 9 sweep_id(s), one colour per sweep_id, each named in the key (matplotlib tab20). The value is spread over the sweep_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.65; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
