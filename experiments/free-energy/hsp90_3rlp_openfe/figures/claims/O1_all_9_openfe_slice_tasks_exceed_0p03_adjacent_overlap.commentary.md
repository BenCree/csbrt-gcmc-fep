# O1_all_9_openfe_slice_tasks_exceed_0p03_adjacent_overlap

STAGE-1 OPENFE HYBRID-TOPOLOGY OVERLAP. Replacing SOMD2 single-topology morphing with OpenFE RelativeHybridTopologyProtocol achieves minimum first off-diagonal MBAR overlap >= 0.03 across all 9 Stage-1 slice tasks including the ring-breaking edge cmpd 9 -> cmpd 7.

binomial_count = 0.8889, 95% CI [0.5175, 0.9972] over 9 task_id(s); claimed range [0.65, 1]: UNVERIFIABLE. the exact 95% Clopper-Pearson CI [0.5175, 0.9972] for the share = 0.8889 (8 of 9 task_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.0391 against 0.5), 9 independent task_id(s), nothing resampled straddles a bound of the claimed range [0.65, 1]; the data cannot tell which side the value is on

System hsp90_3rlp_openfe; 9 rows, level test_case; data slice_runs: data/slice_runs.csv

The canvas: x axis slice_runs.overlap_ge_0p03 (1), y axis slice_runs.overlap_ge_0p03 (1). 9 points from data/slice_runs.csv; one point is one row. 9 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.65; claimed upper bound at 1; estimate at 0.888889. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
