# ACT21_STAGE_KA2_all_14_gpu_manifest_tasks_valid_KNOWN_ANSWER

KNOWN ANSWER: All 14 staged GPU tasks (2 QM + 6 Arm A 27.5 ns + 6 Arm B 25.0 ns) verify staged topology files, unrestrained k_CA=0.0 schedule, streamed chunk=250 memory guard, and SLURM/flock fair-share packing (14/14 Clopper-Pearson 95% CI [0.768, 1.0]).

binomial_count = 1, 95% CI [0.7684, 1] over 14 task_id(s); claimed range [0.75, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7684, 1] for the share = 1 (14 of 14 task_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.000122 against 0.5), 14 independent task_id(s), nothing resampled lies within the claimed range [0.75, 1]

System cry1_cry2_minimax_dual_leads_spo_md; 14 rows, level test_case; data staged_all_tasks_14: data/staged_all_tasks_14.csv

The canvas: x axis staged_all_tasks_14.protocol_and_pack_ok (1), y axis staged_all_tasks_14.protocol_and_pack_ok (1). 14 points from data/staged_all_tasks_14.csv; one point is one row. 14 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.75; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
