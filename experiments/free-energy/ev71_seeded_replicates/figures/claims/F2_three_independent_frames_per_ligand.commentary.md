# F2_three_independent_frames_per_ligand

PREDICTION, required to hold. Every state-A ligand has six density-series runs with distinct recorded GCMC seeds, so three distinct runs, seeds and restart files must be available for each.

binomial_count = 1, 95% CI [0.8628, 1] over 25 ligand(s); claimed range [0.8, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.8628, 1] for the share = 1 (25 of 25 ligand(s) pass, 0 dropped as missing; exact two-sided binomial p = 5.96e-08 against 0.5), 25 independent ligand(s), nothing resampled lies within the claimed range [0.8, 1]

System ev71_seeded_replicates; 25 rows, level real; data ligand_frames: data/ligand_frames.csv

The canvas: x axis ligand_frames.three_distinct_frames (1), y axis ligand_frames.three_distinct_frames (1). 25 points from data/ligand_frames.csv; one point is one row. 25 ligand(s), all points one colour, because more than 20 colours cannot be read. The value is spread over the ligand on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.8; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
