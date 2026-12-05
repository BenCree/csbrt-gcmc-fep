# P4_ligand_aware_f1_exceeds_all_sites_free

PREDICTION, secondary arm. Dropping points inside the ligand's volume raises the GCMC F1 in more than half the receptors, free run, because those points cannot match a holo crystal water.

sign_test = 0.5455, 95% CI [0.2727, 0.8182] over 11 receptor(s); claimed range [0.5, 1]: UNVERIFIABLE. the 95% CI [0.2727, 0.8182] for sign_test = 0.5455 (6 of 11 receptor(s) are the event, exact two-sided binomial p = 1 against 0.5), resampling 11 receptor(s) straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on

System gcmc_placement_f1; 14 rows, level reference; data f1_free: data/f1_free.csv

The canvas: x axis f1_free.d_la_vs_all (dimensionless), y axis f1_free.d_la_vs_all (dimensionless). 14 points from data/f1_free.csv; one point is one row. 14 receptor(s), one colour per receptor, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
