# Open Questions and Proposed Experiments: hsp90_3rlp_input_audit

Directory: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit`  
Questions: 7 open (0 answered, 7 total)

## Q_UNVERIFIABLE_RP1_receptor_and_protocol_checks_pass [unverifiable]

**Question**: Claim `RP1_receptor_and_protocol_checks_pass` (binomial_count) returned unverifiable: the exact 95% Clopper-Pearson CI [0.6152, 0.9979] for the share = 0.9167 (11 of 12 check_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.00635 against 0.5), 12 independent check_id(s), nothing resampled straddles a bound of the claimed range [0.65, 1]; the data cannot tell which side the value is on. What cohort size, resampling unit, or estimator change would resolve it?

**Answer**: *(unanswered; link an LLM via `--llm` or answer via `claimcheck.mcp_server`)*

## Q_UNVERIFIABLE_RC1_random_draw_vs_crystal_water_clearance_RANDOM_CONTROL [unverifiable]

**Question**: Claim `RC1_random_draw_vs_crystal_water_clearance_RANDOM_CONTROL` (spearman) returned unverifiable: claimed 0.0 lies within the 95% CI [-0.806, 0.557] for r = -0.178, resampling 11 ligand(s) — but that interval is 1.362 wide, over the 1.0 at which it stops discriminating. The data cannot tell, which is not the same as the claim holding. What cohort size, resampling unit, or estimator change would resolve it?

**Answer**: *(unanswered; link an LLM via `--llm` or answer via `claimcheck.mcp_server`)*

## Q_BELIEF_1_distance_ruler_validated_is_precondition_of_ligand_inputs_sound [open_assumption]

**Question**: Untested belief assumption `distance_ruler_validated --is_precondition_of--> ligand_inputs_sound` (status: untested). What experiment and registered claim would test it?

**Answer**: *(unanswered; link an LLM via `--llm` or answer via `claimcheck.mcp_server`)*

## Q_BELIEF_2_planted_defects_refused_is_precondition_of_ligand_inputs_sound [open_assumption]

**Question**: Untested belief assumption `planted_defects_refused --is_precondition_of--> ligand_inputs_sound` (status: untested). What experiment and registered claim would test it?

**Answer**: *(unanswered; link an LLM via `--llm` or answer via `claimcheck.mcp_server`)*

## Q_BELIEF_3_planted_defects_refused_is_precondition_of_network_edges_sound [open_assumption]

**Question**: Untested belief assumption `planted_defects_refused --is_precondition_of--> network_edges_sound` (status: untested). What experiment and registered claim would test it?

**Answer**: *(unanswered; link an LLM via `--llm` or answer via `claimcheck.mcp_server`)*

## Q_BELIEF_4_planted_defects_refused_is_precondition_of_protocol_and_seeds_so [open_assumption]

**Question**: Untested belief assumption `planted_defects_refused --is_precondition_of--> protocol_and_seeds_sound` (status: untested). What experiment and registered claim would test it?

**Answer**: *(unanswered; link an LLM via `--llm` or answer via `claimcheck.mcp_server`)*

## Q_BELIEF_5_zip_corruptions_refused_is_precondition_of_inspection_zip_verifi [open_assumption]

**Question**: Untested belief assumption `zip_corruptions_refused --is_precondition_of--> inspection_zip_verified` (status: untested). What experiment and registered claim would test it?

**Answer**: *(unanswered; link an LLM via `--llm` or answer via `claimcheck.mcp_server`)*
