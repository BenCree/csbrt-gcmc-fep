# M1_titration_curve_does_not_fall_as_B_rises

Occupancy rises with B in a grand canonical ensemble, so at least 90% of the 35 adjacent window pairs should not fall by more than 0.1 water. A noisy window, as in Ludovic's Figure 9 where 10 points were excluded, shows here as pairs that fall.

fraction = 0.8286, 95% CI [0.7143, 0.9429] over 35 pair(s); claimed range [0.9, 1]: UNVERIFIABLE. the 95% CI [0.7143, 0.9429] for fraction = 0.8286, resampling 35 pair(s) straddles a bound of the claimed range [0.9, 1]; the data cannot tell which side the value is on

System ev71_gci_titration_pilot; 35 rows, level test_case; data pairs: data/pairs.csv

Two-panel figure over 35 observations from data/pairs.csv (35 pair(s)). Panel a: frequency histogram of pairs.monotone_ok (1) with uniform reference line. Panel b: running average vs number of observations (1 to 35) with claimed value/bounds, final estimate, and shaded 95% CI band.
