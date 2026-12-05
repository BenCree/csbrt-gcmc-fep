# water_recovery.png

**Caption.** GCMC water placement against a count-matched accessible control in the p38, tyk2 and
thrombin pockets of the hidden-hit bench (p38 3, thrombin 2, tyk2 1 deposited water oxygens inside the 8 A GCMC
sphere, the legend giving the count per target). One point is one deposited water: its distance to
the nearest GCMC site of occupancy >= 0.5 against its distance to the nearest point of the control,
as many points as that arm has sites, drawn uniformly in the water-accessible volume of the same
sphere (no receptor heavy atom within 2.6 A). Dashed line y = x; dotted lines the 1.5 A recovery
criterion on each axis. No error bars: one point is one water, not an estimate. The intervals are
in results/claims.json (W11, W15 per target).

**The x axis is ONE draw** (the first of the 200, seed 20261113), because a paired plot needs one
control position per water. It is not the control's rate: that is `p_random_recovered` in the same
table, the share of all 200 draws in which some control point lands within 1.5 A of that water,
and the 200-draw band of the target-level recall is in data/placement_summary.csv on the
accessible_random_matched row. W15 adjudicates the rate; W12 and W13 read a thresholded version of
it that cannot fire and carry a note saying so.

**How to read it.** A point below the dashed line is a water the GCMC arm is closer to than the
control is. A point in the lower left quadrant of the dotted lines is recovered by both arms, in
the lower right by GCMC only, in the upper left by the control only. The claims adjudicate the
counts: W11 the share of waters GCMC recovers, W12 the control's share, W13 the paired sign test
over the waters where the two arms disagree.

**Data.** /home/ben/code/projects/water-network/gcmc-miel/gcmc_ab_targets/data/water_recovery_<target>.csv,
written by the `water_tables` rule of that directory's Snakefile from thira job 107450.

