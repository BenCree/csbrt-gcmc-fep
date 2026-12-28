# E2_ti_agrees_with_mbar

Soft-core TI (du/dlambda finite differences integrated across 22 windows) agrees with MBAR across all 12 tasks.

pearson r = +1.000, 95% CI [+1.000, +1.000] over 13 task_id(s), p < 0.0005, R² = 0.999 (on values); claimed range [0.8, 1]: AGREES. the 95% CI [1.000, 1.000] for r = 1.000, resampling 13 task_id(s) lies within the claimed range [0.8, 1]

System hsp90_3rlp_openfe_22win_spo_ti_completion; 13 rows, level reference; data openfe_22win_tasks: data/openfe_22win_tasks.csv

The canvas: x axis openfe_22win_tasks.ddg_mbar_kcal_mol (kcal/mol), y axis openfe_22win_tasks.ddg_ti_kcal_mol (kcal/mol). 13 points from data/openfe_22win_tasks.csv; one point is one row. 13 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in kcal/mol. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
