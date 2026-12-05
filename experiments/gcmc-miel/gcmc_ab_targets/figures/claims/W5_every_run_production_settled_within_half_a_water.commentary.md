# W5_every_run_production_settled_within_half_a_water

NOT BLIND, and said so: thrombin's receipt was read before this was registered and gives a drift of +0.648 waters, above the 0.5 the package's own acceptance check (gcmc_md_water/cluster/check_gcmc_md.py, tol = 0.5) calls UNSETTLED. It is registered because the quarantine decision has to be adjudicated rather than asserted: an unsettled production run is one whose pocket was still filling, which biases the occupancy of every late-filling site low and so biases the occupancy >= 0.5 shortlist that W11, W6 and W7 all use. check_gcmc_md.check() itself cannot be called here: it FAILs any run with no md.log, and this experiment has no plain-MD stage, so the criterion is applied to the same receipt fields it reads.

fraction = 0.3333, 95% CI [0, 1] over 3 run(s); claimed range [0.99, 1]: UNVERIFIABLE. the 95% CI [0, 1] for fraction = 0.3333, resampling 3 run(s) straddles a bound of the claimed range [0.99, 1]; the data cannot tell which side the value is on

System gcmc_ab_targets; 3 rows, level reference; data cost: data/gcmc_cost.csv

The canvas: x axis cost.production_drift_ok (1), y axis cost.production_drift_ok (1). 3 points from data/gcmc_cost.csv; one point is one row. 3 run(s), one colour per run, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
