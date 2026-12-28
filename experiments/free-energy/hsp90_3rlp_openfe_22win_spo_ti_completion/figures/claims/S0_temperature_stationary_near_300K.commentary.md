# S0_temperature_stationary_near_300K

Phase 1a S0 kinetic temperature stays within [295, 305] K around 300 K thermostat.

mean = 300.3, 95% CI [300.2, 300.4] over 6 s0_run_id(s); claimed range [295, 305]: AGREES. the 95% CI [300.2, 300.4] for mean = 300.3, resampling 6 s0_run_id(s) lies within the claimed range [295, 305]

System hsp90_3rlp_openfe_22win_spo_ti_completion; 6 rows, level test_case; data s0_spo_runs: data/s0_spo_runs.csv

The canvas: x axis s0_spo_runs.temperature_K_mean (K), y axis s0_spo_runs.temperature_K_mean (K). 6 points from data/s0_spo_runs.csv; one point is one row. 6 s0_run_id(s), one colour per s0_run_id, each named in the key (matplotlib tab20). The value is spread over the s0_run_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 295; claimed upper bound at 305; estimate at 300.283. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
