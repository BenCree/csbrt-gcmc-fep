# P1_fepplus_gcmc_beats_openfe_nogcmc_on_most_waterset_targets

PREDICTION. Active-GCMC Schrodinger FEP+ 21-4 achieves lower per-target ligand dG RMSE than no-GCMC OpenFE 2024 on most of the 8 Ross et al. water_set targets, so openfe_minus_fepplus_dg_rmse is positive on > 50% of targets.

sign_test = 0.875, 95% CI [0.625, 1] over 8 target(s); claimed range [0.5, 1]: AGREES. the 95% CI [0.625, 1] for sign_test = 0.875 (7 of 8 target(s) are the event, exact two-sided binomial p = 0.0703 against 0.5), resampling 8 target(s) lies within the claimed range [0.5, 1]

System water_regime_atlas; 8 rows, level reference; data waterset_targets: data/waterset_targets.csv

The canvas: x axis waterset_targets.openfe_minus_fepplus_dg_rmse (kcal/mol), y axis waterset_targets.openfe_minus_fepplus_dg_rmse (kcal/mol). 8 points from data/waterset_targets.csv; one point is one row. 8 target(s), one colour per target, each named in the key (matplotlib tab20). The value is spread over the target on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.5; claimed upper bound at 1; estimate at 0.875. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
