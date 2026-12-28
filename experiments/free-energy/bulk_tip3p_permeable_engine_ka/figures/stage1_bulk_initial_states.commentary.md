# Figure Commentary: Stage-1 Cumulative Radial Active Water Profiles

**Caption:** Bulk TIP3P periodic water box (`30.0 x 30.0 x 30.0 A`, `72` staged GCMC tasks across `3` engines and `8` seeds per condition); each curve shows the cumulative count of active water oxygen atoms within minimum-image radial distance `r` of `(15.0, 15.0, 15.0) A` at `t = 0`. Blue solid curve: `empty_eq` initial state (`0` active waters inside `8.0 A`, `818` active outer waters). Green solid curve: `bulk_eq_base` / `failing_twin_m5p5` initial state (`69` active waters inside `8.0 A`, `887` total waters, minimum `O-O` distance `2.468 A`). Orange solid curve: OpenMM CPU energy-minimized `overfilled_eq` initial state (`111` active waters inside `8.0 A`, `1.5483 g/mL`, `928` total waters, minimum `O-O` distance `2.602 A`, unrestrained PME energy `-11.15 kcal/mol` per water). Grey dashed curve: analytical standard continuum count `(4/3) pi r^3 / 30.345 A^3` (`70.68` waters at `8.0 A`, `0.9858 g/mL`). Black dotted vertical line: permeable GCMC sphere boundary (`r = 8.0 A`). No error bars are drawn because `t = 0` staged coordinates are deterministic.

## Physical Check

All three initial states share identical cumulative radial slope outside `r = 8.0 A`, confirming that neither `empty_eq` deletion nor `overfilled_eq` packing perturbs or depletes the `1 atm` surrounding bulk bath.
