# site_occupancy.png

**Caption.** Does occupancy say which GCMC hydration sites to keep? One point is one GCMC site of
one run (p38 108, thrombin 131, tyk2 83 sites, the legend giving the count with a finite distance): its occupancy, the share of the
production cycles in which it held a water, against its distance to the nearest deposited water
oxygen inside the sphere. Dashed vertical line the occupancy 0.5 shortlist; dotted horizontal line
the 1.5 A recovery criterion. No error bars: one point is one site, and a per-site occupancy
interval would need the per-cycle record (`--frames`), which these runs did not write.

**How to read it.** Points in the lower right are sites that are both occupied and on a
crystallographic water. If the points on the water (below the dotted line) are spread evenly in
occupancy, then occupancy does not identify them, and the selection step of the water A/B cannot
use it. W6 adjudicates that as a recovery at shortlist depth with the exact hypergeometric p
against the chance share of shortlist places; W7 is the same with the shortlist permuted.

**Data.** /home/ben/code/projects/water-network/gcmc-miel/gcmc_ab_targets/data/gcmc_sites_<target>.csv.

