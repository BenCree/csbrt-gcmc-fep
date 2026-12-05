# RC1_permuted_receptor_does_not_track_enclosure_RANDOM_CONTROL

RANDOM CONTROL. A seeded uniform random draw per receptor (seed 20261205) must show zero rank correlation with solute_heavy_atoms_4a across the 9 receptors.

spearman r = +0.076, 95% CI [-0.821, +0.763] over 9 receptor_id(s), p = 0.85, R² = 0.006 (on ranks); claimed +0.00: UNVERIFIABLE. claimed 0.0 lies within the 95% CI [-0.821, 0.763] for r = 0.076, resampling 9 receptor_id(s) — but that interval is 1.584 wide, over the 1.0 at which it stops discriminating. The data cannot tell, which is not the same as the claim holding

System gci_regime_diagnostic; 9 rows, level reference; data receptor_sites: data/receptor_sites.csv

The canvas: x axis receptor_sites.rand_score (1), y axis receptor_sites.solute_heavy_atoms_4a (1). 9 points from data/receptor_sites.csv; one point is one row. 9 receptor_id(s), one colour per receptor_id, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
