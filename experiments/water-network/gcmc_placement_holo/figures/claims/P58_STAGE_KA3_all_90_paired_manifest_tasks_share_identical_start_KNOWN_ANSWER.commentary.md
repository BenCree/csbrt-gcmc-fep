# P58_STAGE_KA3_all_90_paired_manifest_tasks_share_identical_start_KNOWN_ANSWER

KNOWN ANSWER: All 90 manifest tasks verify existing shared holo_start.prmtop and holo_start_reduced.rst7 SHA-256 digests across paired GCMC and plain MD protocols, shared 40 ps NPT seeds, homogeneous K=3 receptor-protocol GPU packs, and g0/g1 node exclusion (90/90 Clopper-Pearson 95% CI [0.960, 1.0]).

binomial_count = 1, 95% CI [0.9598, 1] over 90 task_id(s); claimed range [0.92, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.9598, 1] for the share = 1 (90 of 90 task_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 1.62e-27 against 0.5), 90 independent task_id(s), nothing resampled lies within the claimed range [0.92, 1]

System gcmc_placement_holo; 90 rows, level test_case; data staged_tasks_90: data/staged_tasks_90.csv

The canvas: x axis staged_tasks_90.protocol_and_pack_ok (1), y axis staged_tasks_90.protocol_and_pack_ok (1). 90 points from data/staged_tasks_90.csv; one point is one row. 90 task_id(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.92; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
