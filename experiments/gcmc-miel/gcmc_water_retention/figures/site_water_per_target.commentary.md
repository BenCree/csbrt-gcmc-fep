# site_water_per_target.png

**Caption.** Deposited water inside the binding site of each of the 15 PLBenchmark targets,
against the resolution the structure was solved at. One point is one target: the number of
deposited water oxygens within 8 A of the centroid of its co-crystal ligand, counted in the
deposited entry named by the target's own 00_data/target.yml. The dashed line is 9, the smallest
cohort at which a per-target count claim can agree with a range starting at 0.5, because the exact
Clopper-Pearson lower bound at n of n is 0.025^(1/n). No error bars: one point is a count of a
single structure, not an estimate.

**What it shows.** The median target holds 4 waters in its site and 2 of 15
reach 9, so a retention experiment scored per target cannot resolve anything on this benchmark at
this radius. Resolution does not rescue it: the three best-resolved structures here are not the
three with the most site water. A cohort large enough has to come from more targets pooled with
the target as a stratum, from a larger radius, which changes the question from pocket water to
surface water, or from a different structure source.

**Data.** /home/ben/code/projects/water-network/gcmc-miel/gcmc_water_retention/data/cohort_sizing.csv,
written by the `cohort_sizing` rule of that directory's Snakefile from the deposited entries in
/home/ben/code/shared/data/pdb_entries.

