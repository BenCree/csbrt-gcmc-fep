# STD1_enclosure_anti_correlates_with_open_solid_angle_STANDARD

STANDARD geometric comparator. Across the 9 receptor sites, the count of solute heavy atoms inside the 4.0 A sphere anti-correlates with the unobstructed boundary solid-angle fraction out to 6.0 A.

spearman r = -0.521, 95% CI [-0.974, +0.309] over 9 receptor_id(s), p = 0.16, R² = 0.271 (on ranks); claimed range [-1, -0.2]: UNVERIFIABLE. the 95% CI [-0.974, 0.309] for r = -0.521, resampling 9 receptor_id(s) straddles a bound of the claimed range [-1, -0.2]; the data cannot tell which side the value is on

System gci_regime_diagnostic; 9 rows, level reference; data receptor_sites: data/receptor_sites.csv

The canvas: x axis receptor_sites.solute_heavy_atoms_4a (1), y axis receptor_sites.open_solid_angle_frac (1). 9 points from data/receptor_sites.csv; one point is one row. 9 receptor_id(s), one colour per receptor_id, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
