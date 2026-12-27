# HYST_480CYC_STAGE_KNOWN_ANSWER

KNOWN ANSWER: All 32 staged Arm 4A 480-cycle SPO-GCMC tasks (EV-A71 HS001, CRY1 7DLI, CRY2 7V8Z) pass PDB-only, unique seed, 44-window schedule, clearance >= 2.0 A, SHA-256, and Guard-8 checks.

binomial_count = 1, 95% CI [0.8911, 1] over 32 task_uid(s); claimed range [0.8, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.8911, 1] for the share = 1 (32 of 32 task_uid(s) pass, 0 dropped as missing; exact two-sided binomial p = 4.66e-10 against 0.5), 32 independent task_uid(s), nothing resampled lies within the claimed range [0.8, 1]

System gci_flexible_pocket_and_480cyc_closure; 32 rows, level reference; data hyst_480cyc_32: data/hyst_480cyc_32.csv

The canvas: x axis hyst_480cyc_32.staging_verified_ok (1), y axis hyst_480cyc_32.staging_verified_ok (1). 32 points from data/hyst_480cyc_32.csv; one point is one row. 32 task_uid(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the task_uid on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.8; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
