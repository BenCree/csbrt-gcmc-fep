# F5_random_control_does_not_track_water_difference

RANDOM CONTROL, required to hold. A seeded uniform draw per ligand against the mean final-frame difference; also displays how wide an interval 24 ligands buy.

spearman r = -0.245, 95% CI [-0.601, +0.166] over 25 ligand(s), p = 0.23, R² = 0.060 (on ranks); claimed +0.00: AGREES. claimed 0.0 lies within the 95% CI [-0.601, 0.166] for r = -0.245, resampling 25 ligand(s)

System ev71_seeded_replicates; 25 rows, level real; data ligand_frames: data/ligand_frames.csv

The canvas: x axis ligand_frames.random_control (1), y axis ligand_frames.mean_hamming_final (sites). 25 points from data/ligand_frames.csv; one point is one row. 25 ligand(s), all points one colour, because more than 20 colours cannot be read. No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
