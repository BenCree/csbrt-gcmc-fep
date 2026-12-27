# WLP_PV_R1_clean_token_fixtures_pass

RANDOM CONTROL: Eight clean token-only prose fixtures in config/planted.toml pass with zero false flags (0 of 8 gives [0.0, 0.369]).

binomial_count = 0.125, 95% CI [0.00316, 0.5265] over 8 fixture(s); claimed range [0, 0.5]: UNVERIFIABLE. the exact 95% Clopper-Pearson CI [0.00316, 0.5265] for the share = 0.125 (1 of 8 fixture(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.0703 against 0.5), 8 independent fixture(s), nothing resampled straddles a bound of the claimed range [0, 0.5]; the data cannot tell which side the value is on

System cry1_cry2_water_lead_paper; 8 rows, level toy; data planted_clean: data/planted_clean.csv

The canvas: x axis planted_clean.flagged (dimensionless), y axis planted_clean.flagged (dimensionless). 8 points from data/planted_clean.csv; one point is one row. 8 fixture(s), one colour per fixture, each named in the key (matplotlib tab20). The value is spread over the fixture on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0; claimed upper bound at 0.5; estimate at 0.125. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
