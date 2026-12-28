# P58_EXEC_KA1_all_90_runs_pass_receipt_and_100move_floor_KNOWN_ANSWER

KNOWN ANSWER: All 90 thira runs complete 250 cycles with shared starting SHA-256 digests, zero ghost water leaks, det=+1 Kabsch alignment, K=3 fair-share CPU packing, and >= 100 accepted grand-canonical moves (>= 20 insertions and >= 20 deletions) on every holo_loch_gcmc run.

binomial_count = 1, 95% CI [0.9598, 1] over 90 task_id(s); claimed range [0.92, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.9598, 1] for the share = 1 (90 of 90 task_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 1.62e-27 against 0.5), 90 independent task_id(s), nothing resampled lies within the claimed range [0.92, 1]

System gcmc_placement_holo; 90 rows, level reference; data holo_runs_90: data/holo_runs_90.csv

The canvas: x axis holo_runs_90.run_verified_ok (1), y axis holo_runs_90.run_verified_ok (1). 90 points from data/holo_runs_90.csv; one point is one row. 90 task_id(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.92; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
