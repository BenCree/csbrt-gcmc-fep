# C1_a_target_contributes_at_least_nine_site_waters

THE DESIGN REQUIREMENT, registered as a claim before the sweep ran, and nine is not an invented threshold: it is the smallest n at which a per-target count claim can agree with a range starting at 0.5, because the exact Clopper-Pearson lower bound at n of n is 0.025^(1/n), which is 0.478 at 5 waters, 0.717 at 9 and 0.741 at 10. A target with fewer than nine site waters cannot carry a per-target retention claim that is capable of agreeing, whatever the method does.

mean = 4.467, 95% CI [3.067, 5.933] over 15 target(s); claimed range [9, inf]: REFUTED. the 95% CI [3.067, 5.933] for mean = 4.467, resampling 15 target(s) lies OUTSIDE the claimed range [9, inf]

System gcmc_water_retention; 15 rows, level reference; data cohort: data/cohort_sizing.csv

The canvas: x axis cohort.n_waters_8A (1), y axis cohort.n_waters_8A (1). 15 points from data/cohort_sizing.csv; one point is one row. 15 target(s), one colour per target, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
