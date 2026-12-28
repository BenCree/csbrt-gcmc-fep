# P52_STAGE_KA1_all_72_staged_tasks_and_initial_states_verified_KNOWN_ANSWER

KNOWN ANSWER: All 72 staged tasks satisfy exact 30.0 x 30.0 x 30.0 A cuboidal periodic box geometry, clash-free O-O spacing (>= 2.35 A), 0 active sphere waters in empty_eq, >= 110 active sphere waters in overfilled_eq, 220 ghost waters, frozen massless dummy center in Loch topologies, and unique RNG seeds.

binomial_count = 1, 95% CI [0.9501, 1] over 72 task_uid(s); claimed range [0.9, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.9501, 1] for the share = 1 (72 of 72 task_uid(s) pass, 0 dropped as missing; exact two-sided binomial p = 4.24e-22 against 0.5), 72 independent task_uid(s), nothing resampled lies within the claimed range [0.9, 1]

System bulk_tip3p_permeable_engine_ka; 72 rows, level test_case; data staged_tasks_72: data/staged_tasks_72.csv

The canvas: x axis staged_tasks_72.staging_ok (boolean), y axis staged_tasks_72.staging_ok (boolean). 72 points from data/staged_tasks_72.csv; one point is one row. 72 task_uid(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the task_uid on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.9; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
