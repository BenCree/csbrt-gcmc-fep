# A3_no_completed_arm_without_gcmc_seeding

FEP_SCATTER_DIAGNOSIS.md lines 12 to 14: "There is no completed arm without GCMC. The only no-GCMC item, runs/_nogcmc_smoke, is one ligand (x7259a) at --profile smoke, and it failed the equilibration audit and wrote no production output." Expected 0 of 13 candidate directories.

binomial_count = 0, 95% CI [0, 0.2471] over 13 arm(s); claimed range [0, 0.3]: AGREES. the exact 95% Clopper-Pearson CI [0, 0.2471] for the share = 0 (0 of 13 arm(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.000244 against 0.5), 13 independent arm(s), nothing resampled lies within the claimed range [0, 0.3]

System gcmc_fep_scatter; 13 rows, level real; data arms: data/arms.csv

The canvas: x axis arms.completed_without_gcmc_seed (1), y axis arms.completed_without_gcmc_seed (1). 13 points from data/arms.csv; one point is one row. 13 arm(s), one colour per arm, each named in the key (matplotlib tab20). The value is spread over the arm on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.3; estimate at 0. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
