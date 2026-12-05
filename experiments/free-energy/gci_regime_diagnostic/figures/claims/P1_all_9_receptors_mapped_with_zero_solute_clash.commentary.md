# P1_all_9_receptors_mapped_with_zero_solute_clash

All 9 independent protein families (3 enclosed single-water cavities, 4 enclosed multi-water networks, 2 solvent-connected grooves) yield a valid crystallographic pocket water sphere (4.0 A) with solute clearance >= 2.0 A and zero solute clash (9/9 gives Clopper-Pearson [0.664, 1.0]).

binomial_count = 1, 95% CI [0.6637, 1] over 9 receptor_id(s); claimed range [0.65, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.6637, 1] for the share = 1 (9 of 9 receptor_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00391 against 0.5), 9 independent receptor_id(s), nothing resampled lies within the claimed range [0.65, 1]

System gci_regime_diagnostic; 9 rows, level reference; data receptor_sites: data/receptor_sites.csv

The canvas: x axis receptor_sites.site_valid_ok (1), y axis receptor_sites.site_valid_ok (1). 9 points from data/receptor_sites.csv; one point is one row. 9 receptor_id(s), one colour per receptor_id, each named in the key (matplotlib tab20). The value is spread over the receptor_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.65; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
