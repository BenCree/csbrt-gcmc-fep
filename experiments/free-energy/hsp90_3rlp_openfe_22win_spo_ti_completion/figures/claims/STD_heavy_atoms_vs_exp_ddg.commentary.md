# STD_heavy_atoms_vs_exp_ddg

STANDARD CONTROL: heavy-atom count difference baseline against experimental ddG.

spearman r = -0.459, 95% CI [-1.000, +0.194] over 13 task_id(s), p = 0.12, R² = 0.211 (on ranks); claimed +0.00: UNVERIFIABLE. claimed 0.0 lies within the 95% CI [-1.000, 0.194] for r = -0.459, resampling 13 task_id(s) — but that interval is 1.194 wide, over the 1.0 at which it stops discriminating. The data cannot tell, which is not the same as the claim holding

System hsp90_3rlp_openfe_22win_spo_ti_completion; 13 rows, level reference; data openfe_22win_tasks: data/openfe_22win_tasks.csv

The canvas: x axis openfe_22win_tasks.heavy_atom_diff (1), y axis openfe_22win_tasks.exp_ddg_kcal (kcal/mol). 13 points from data/openfe_22win_tasks.csv; one point is one row. 13 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
