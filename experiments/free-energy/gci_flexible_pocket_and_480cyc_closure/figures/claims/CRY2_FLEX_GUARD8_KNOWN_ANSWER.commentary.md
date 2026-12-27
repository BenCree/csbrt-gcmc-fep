# CRY2_FLEX_GUARD8_KNOWN_ANSWER

KNOWN ANSWER: Every Arm 4B CRY2 row satisfies Guard-8 abs(gpu_hours - wall_seconds * gres_gpu / (3600 * k_packed)) < 1e-6 at k = 6 packed (34.40 GPU-h total).

binomial_count = 1, 95% CI [0.7941, 1] over 16 task_uid(s); claimed range [0.8, 1]: UNVERIFIABLE. the exact 95% Clopper-Pearson CI [0.7941, 1] for the share = 1 (16 of 16 task_uid(s) pass, 0 dropped as missing; exact two-sided binomial p = 3.05e-05 against 0.5), 16 independent task_uid(s), nothing resampled straddles a bound of the claimed range [0.8, 1]; the data cannot tell which side the value is on

System gci_flexible_pocket_and_480cyc_closure; 16 rows, level reference; data cry2_flex_16: data/cry2_flex_16.csv

The canvas: x axis cry2_flex_16.guard8_budget_ok (1), y axis cry2_flex_16.guard8_budget_ok (1). 16 points from data/cry2_flex_16.csv; one point is one row. 16 task_uid(s), one colour per task_uid, each named in the key (matplotlib tab20). The value is spread over the task_uid on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.8; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
