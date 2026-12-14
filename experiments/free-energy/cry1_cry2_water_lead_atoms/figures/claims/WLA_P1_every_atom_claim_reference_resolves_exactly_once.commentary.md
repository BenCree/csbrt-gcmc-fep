# WLA_P1_every_atom_claim_reference_resolves_exactly_once

PREDICTION: Every claim ID named in config/atoms.toml matches one exact relationship in its upstream claims.json file.

fraction = 1, 95% CI [1, 1] over 8 atom(s); claimed range [1, 1]: AGREES. the 95% CI [1, 1] for fraction = 1, resampling 8 atom(s) lies within the claimed range [1, 1]

System cry1_cry2_water_lead_atoms; 107 rows, level test_case; data refs: data/claim_refs.csv

The canvas: x axis refs.resolves (dimensionless), y axis refs.resolves (dimensionless). 107 points from data/claim_refs.csv; one point is one row. 8 atom(s), one colour per atom, each named in the key (matplotlib tab20). The value is spread over the atom on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 1; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
