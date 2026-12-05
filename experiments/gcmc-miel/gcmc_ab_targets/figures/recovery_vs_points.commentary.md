# recovery_vs_points.png

**Caption.** Crystal-water recovery against the number of points an arm placed, in the p38, tyk2
and thrombin pockets of the hidden-hit bench (GCMC runs of thira array job 107450; 3, 1 and 2
deposited waters inside the 8 A sphere). One point is one target and one occupancy floor: the
three floors of each target sit at the site counts p38 108, tyk2 83, thrombin 131. Filled blue markers are the GCMC arm,
open red markers the count-matched random control drawn in the water-accessible volume of the same
sphere (no receptor heavy atom within 2.6 A), 400 seeded draws per arm, seed 20261114. Marker
shape is the target: circle p38, square thrombin, triangle tyk2. Blue bars are the exact two-sided
95% Clopper-Pearson interval over the deposited waters of that target; red bars are the 95%
interval of the control's MEAN rate over the 400 draws, mean +- 1.96 standard errors. The
per-draw band of the control is in the table and is not drawn: a single draw's recall over one to
three waters takes the values 0, 1/3, 2/3 and 1 and so spans almost the whole axis, which says
what one draw does and not how well 400 draws pin the rate down. The dashed grey line
is the uniform-sphere expectation 1 - (1 - (1.5 / 8)^3)^n, what a cloud of n points recovers by
volume alone with no receptor in the sphere.

**What it shows.** The GCMC arm's recovery rate follows the number of points it is allowed to
place, not the placement. At the all-sites count (83 to 131 points) every deposited water is
recovered, and the uniform expectation at that count is 0.42 to 0.58 per water: a arm that large
cannot miss often enough for the test to mean anything. At the 0.5 occupancy floor (6 to 9 points)
the same arm recovers 1 of 6 waters over the three targets. Every blue bar spans most of the unit
interval, because three waters is the largest cohort any of these targets has.

**The control is not the published one.** The campaign's control used seeds 20261112 and 20261113;
this is an independent draw at seed 20261114, count-matched at every floor rather than only at the
0.5 floor, so the comparison can be made at the count where GCMC looks perfect.

**Data.** /home/ben/code/projects/water-network/gcmc-miel/gcmc_ab_targets/data/recovery_vs_count.csv,
written by the `recovery_cohort` rule of that directory's Snakefile from
data/water_recovery_<target>.csv and data/gcmc_cost.csv.
