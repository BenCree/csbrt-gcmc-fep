# HOOK_CONTRACT_12_VERIFIED

Read-only programmatic inspection of csbrt/src/csbrt/{prepare_fep.py,run_fep_leg.py,gci_rex.py,seeding.py,pipeline_utils.py,openfe_settings.yaml} confirming 12/12 SPO-GCMC/OpenFE HREX hook contract items.

binomial_count = 1, 95% CI [0.7354, 1] over 12 contract_id(s); claimed range [0.7, 1]: AGREES. the exact 95% Clopper-Pearson CI [0.7354, 1] for the share = 1 (12 of 12 contract_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.000488 against 0.5), 12 independent contract_id(s), nothing resampled lies within the claimed range [0.7, 1]

System openfe_interleaved_spo_rbfe; 12 rows, level reference; data hook_contract_12: data/hook_contract_12.csv

The canvas: x axis hook_contract_12.verified_in_spec_ok (1), y axis hook_contract_12.verified_in_spec_ok (1). 12 points from data/hook_contract_12.csv; one point is one row. 12 contract_id(s), one colour per contract_id, each named in the key (matplotlib tab20). The value is spread over the contract_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at 0.7; claimed upper bound at 1; estimate at 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
