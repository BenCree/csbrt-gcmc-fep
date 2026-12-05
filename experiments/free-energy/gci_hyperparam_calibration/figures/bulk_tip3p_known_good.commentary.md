# Bulk TIP3P 4.0 A Sphere Known-Good Titration

**System:** Cubic 30 A pure TIP3P water box at 300 K (`radius = 4.0 A`, `num_ghost_waters = 100`, `V_0 = 30.345 A^3`, `mu'_sol = -6.09 kcal/mol`).

**Cohort:** 8 independent random seeds across 36 Adams B rungs (-30 to -4).

**Marks and lines:** Green filled circles with solid line show the seed-mean occupancy of the restrained impermeable sphere (outer wall excluding bulk waters at r >= 4.05 A, inner wall confining GCMC pool waters at r <= 3.90 A). Purple squares with dashed line show the unrestrained permeable sphere without boundary walls. Vertical dotted grey line marks bulk TIP3P equilibrium B_equil = -8.037 (theoretical occupancy 8.834 waters). Error bars show +/- 1 SD across the 8 independent seeds.
