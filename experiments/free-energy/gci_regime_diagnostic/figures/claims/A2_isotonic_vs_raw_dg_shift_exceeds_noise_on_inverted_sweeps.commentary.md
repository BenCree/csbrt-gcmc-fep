# A2_isotonic_vs_raw_dg_shift_exceeds_noise_on_inverted_sweeps

Tests whether the free-energy shift |dg_raw_trapezoid - dg_isotonic| across the 9 archived 5 ns sweeps exceeds 0.05 kcal/mol on average, quantifying the integration distortion introduced by non-monotonic independent windows.

mean = 0.5501, 95% CI [0.289, 0.8131] over 9 sweep_id(s); claimed range [0.05, inf]: AGREES. the 95% CI [0.289, 0.8131] for mean = 0.5501, resampling 9 sweep_id(s) lies within the claimed range [0.05, inf]

System gci_regime_diagnostic; 9 rows, level test_case; data archived_sweeps: data/archived_sweeps.csv

The canvas: x axis archived_sweeps.abs_dg_raw_minus_isotonic_kcal (kcal/mol), y axis archived_sweeps.abs_dg_raw_minus_isotonic_kcal (kcal/mol). 9 points from data/archived_sweeps.csv; one point is one row. 9 sweep_id(s), one colour per sweep_id, each named in the key (matplotlib tab20). The value is spread over the sweep_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.05; estimate at 0.550134. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
