# ACT21_RUN_KA1_all_14_gpu_receipts_content_verified_KNOWN_ANSWER

KNOWN ANSWER: All 14 GPU receipts (2 QM + 6 Arm A 27.5 ns + 6 Arm B 25.0 ns) pass two-sided content verification, Guard-8 GPU-hour reconciliation, proper Kabsch det=+1 alignment, and zero ghost-water leakage (14/14 CI [0.768, 1.0]).

binomial_count = 1, 95% CI [0.7684, 1] over 14 run_id(s); claimed range [0.75, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7684, 1] for the share = 1 (14 of 14 run_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.000122 against 0.5), 14 independent run_id(s), nothing resampled lies within the claimed range [0.75, 1]

System cry1_cry2_minimax_dual_leads_spo_md; 14 rows, level real; data all_gpu_runs_14: data/all_gpu_runs_14.csv

The canvas: x axis all_gpu_runs_14.run_verified_ok (1), y axis all_gpu_runs_14.run_verified_ok (1). 14 points from data/all_gpu_runs_14.csv; one point is one row. 14 run_id(s), one colour per run_id, each named in the key (matplotlib tab20). The value is spread over the run_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.75; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
