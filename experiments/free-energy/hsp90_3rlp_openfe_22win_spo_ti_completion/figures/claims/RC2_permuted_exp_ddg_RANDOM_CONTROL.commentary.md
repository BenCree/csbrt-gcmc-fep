# RC2_permuted_exp_ddg_RANDOM_CONTROL

RANDOM CONTROL: seeded permutation of experimental ddG yields null rank correlation with 22-window MBAR.

spearman r = +0.146, 95% CI [-0.494, +0.756] over 13 task_id(s), p = 0.64, R² = 0.021 (on ranks); claimed +0.00: UNVERIFIABLE. claimed 0.0 lies within the 95% CI [-0.494, 0.756] for r = 0.146, resampling 13 task_id(s) — but that interval is 1.250 wide, over the 1.0 at which it stops discriminating. The data cannot tell, which is not the same as the claim holding

System hsp90_3rlp_openfe_22win_spo_ti_completion; 13 rows, level reference; data openfe_22win_tasks: data/openfe_22win_tasks.csv

The canvas: x axis openfe_22win_tasks.exp_ddg_permuted (kcal/mol), y axis openfe_22win_tasks.ddg_mbar_kcal_mol (kcal/mol). 13 points from data/openfe_22win_tasks.csv; one point is one row. 13 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The straight line is y = x, at 0.6 pt; both columns are in kcal/mol. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
