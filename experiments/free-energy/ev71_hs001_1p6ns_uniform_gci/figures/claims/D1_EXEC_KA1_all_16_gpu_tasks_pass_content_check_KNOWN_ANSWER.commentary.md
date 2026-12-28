# D1_EXEC_KA1_all_16_gpu_tasks_pass_content_check_KNOWN_ANSWER

KNOWN ANSWER: All 16 coupled 44-window 320-cycle 1.60 ns/window uniform Loch GCI GPU tasks pass SHA-256 verification, connected swap graph, ghost buffer >= 20, finite three-estimator free energies, non-g0/g1 host check, and finite thermodynamic logs.

binomial_count = 1, 95% CI [0.7941, 1] over 16 task_uid(s); claimed range [0.75, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7941, 1] for the share = 1 (16 of 16 task_uid(s) pass, 0 dropped as missing; exact two-sided binomial p = 3.05e-05 against 0.5), 16 independent task_uid(s), nothing resampled lies within the claimed range [0.75, 1]

System ev71_hs001_1p6ns_uniform_gci; 16 rows, level real; data d1_gpu_receipts_16: data/d1_gpu_task_receipts_16.csv

The canvas: x axis d1_gpu_receipts_16.receipt_ok (boolean), y axis d1_gpu_receipts_16.receipt_ok (boolean). 16 points from data/d1_gpu_task_receipts_16.csv; one point is one row. 16 task_uid(s), one colour per task_uid, each named in the key (matplotlib tab20). The value is spread over the task_uid on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.75; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
