# M3_pooled_curve_does_not_fall_as_B_rises

The question the second seed was run for. If the falls in the first seed are seed noise, averaging two seeds should remove some of them and at least 90% of pairs should not fall.

fraction = 0.7429, 95% CI [0.6, 0.8857] over 35 pair(s); claimed range [0.9, 1]: REFUTED. the 95% CI [0.6, 0.8857] for fraction = 0.7429, resampling 35 pair(s) lies OUTSIDE the claimed range [0.9, 1]

System ev71_gci_titration_pilot; 35 rows, level test_case; data pairs_pooled: data/pairs_pooled.csv

Two-panel figure over 35 observations from data/pairs_pooled.csv (35 pair(s)). Panel a: frequency histogram of pairs_pooled.monotone_ok (1) with uniform reference line. Panel b: running average vs number of observations (1 to 35) with claimed value/bounds, final estimate, and shaded 95% CI band.
