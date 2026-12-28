# KA3_self_copy_mae_diff_zero_KNOWN_ANSWER

KNOWN ANSWER: exact self-copy produces mae_difference = 0.0.

mae_difference = +0.000, 95% CI [+0.000, +0.000] over 13 task_id(s), p = 1; claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [0.000, 0.000] for mae_difference = 0.000, resampling 13 task_id(s)

System hsp90_3rlp_openfe_22win_spo_ti_completion; 13 rows, level reference; data openfe_22win_tasks: data/openfe_22win_tasks.csv

The canvas: x axis openfe_22win_tasks.ddg_mbar_kcal_mol (kcal/mol), y axis ddg_mbar_self_copy, ddg_mbar_self_copy (kcal/mol). Two-series scatter over the same 13 rows from data/openfe_22win_tasks.csv; one point per series per row. Filled dark circles are ddg_mbar_self_copy (kcal/mol) and grey triangles are ddg_mbar_self_copy (kcal/mol); each is named in the key. The solid line is y = x, at 0.6 pt; all three columns are in kcal/mol. The claim is mean(|ddg_mbar_self_copy - openfe_22win_tasks.ddg_mbar_kcal_mol|) - mean(|ddg_mbar_self_copy - openfe_22win_tasks.ddg_mbar_kcal_mol|); its interval is the paired bootstrap over 13 task_id(s), stated in the result line above and not drawn on the canvas. No error bars are drawn: the interval in the result line above belongs to the difference, not to any point.
