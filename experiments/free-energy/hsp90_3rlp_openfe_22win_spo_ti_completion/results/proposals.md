# Open Questions and Proposed Experiments: hsp90_3rlp_openfe_22win_spo_ti_completion

Directory: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe_22win_spo_ti_completion`  
Questions: 0 open (4 answered, 4 total)

## Q_UNVERIFIABLE_STD_heavy_atoms_vs_exp_ddg [unverifiable]

**Question**: Claim `STD_heavy_atoms_vs_exp_ddg` (spearman) returned unverifiable: claimed 0.0 lies within the 95% CI [-1.000, 0.194] for r = -0.459, resampling 13 task_id(s) — but that interval is 1.194 wide, over the 1.0 at which it stops discriminating. The data cannot tell, which is not the same as the claim holding. What cohort size, resampling unit, or estimator change would resolve it?

**Proposed experiment** (claimcheck.propose, 2026-12-28T00:55:20Z): Evaluate heavy-atom count difference across all 13 unique ligand transformations of the hsp90_kung network with edge_id as the resampling unit. Thirteen distinct edges replace three repeated edges and narrow the rank-correlation confidence interval below 1.0.
**Expected cost**: 10 seconds of local CPU on existing historical_edges_reference.csv.

```toml
[[relationships]]
id = "STD_heavy_atoms_vs_exp_ddg_13edges"
x = "hsp90_all_edges.heavy_atom_diff"
y = "hsp90_all_edges.exp_ddg_kcal"
kind = "correlation"
method = "spearman"
claimed_range = [-0.6, 0.6]
resampling_unit = "edge_id"
```

## Q_UNVERIFIABLE_RC2_permuted_exp_ddg_RANDOM_CONTROL [unverifiable]

**Question**: Claim `RC2_permuted_exp_ddg_RANDOM_CONTROL` (spearman) returned unverifiable: claimed 0.0 lies within the 95% CI [-0.494, 0.756] for r = 0.146, resampling 13 task_id(s) — but that interval is 1.250 wide, over the 1.0 at which it stops discriminating. The data cannot tell, which is not the same as the claim holding. What cohort size, resampling unit, or estimator change would resolve it?

**Proposed experiment** (claimcheck.propose, 2026-12-28T00:55:20Z): Expand the 22-window OpenFE benchmark across all 13 unique hsp90_kung edges (3 replicates per edge, 39 tasks across 13 edge_id clusters) and test a seeded permutation of experimental ddG against MBAR ddG. Clustering over 13 unique edges increases distinct rank support and narrows the null interval.
**Expected cost**: 26 additional 22-window tasks (~18 GPU-hours packed K=2 on m0 Blackwell and j0/j1 RTX 4090).

```toml
[[relationships]]
id = "RC2_permuted_exp_ddg_13edges_RANDOM_CONTROL"
x = "hsp90_22win_13edges.exp_ddg_permuted"
y = "hsp90_22win_13edges.ddg_mbar_kcal_mol"
kind = "correlation"
method = "spearman"
claimed_range = [-0.6, 0.6]
resampling_unit = "edge_id"
```

## Q_BELIEF_1_checker_sound_is_precondition_of_openfe_22win_complete [open_assumption]

**Question**: Untested belief assumption `checker_sound --is_precondition_of--> openfe_22win_complete` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (claimcheck.propose, 2026-12-28T00:55:21Z): Link the precondition belief edge directly to KA1_corrupted_receipts_refused_KNOWN_ANSWER via tested_by and add an 8-defect corrupted real-receipt suite mutated from completed 22-window task_12 outputs. Refusing 8 of 8 mutated production receipts proves the acceptance checker catches real pipeline defects.
**Expected cost**: 5 seconds of local CPU inside rule stage_openfe_22win.

```toml
[[relationships]]
id = "KA1b_mutated_prod_receipts_refused_KNOWN_ANSWER"
x = "acceptance_prod_corrupted.refused"
y = "acceptance_prod_corrupted.refused"
kind = "value"
method = "binomial_count"
claimed_range = [0.6, 1.0]
resampling_unit = "fixture_id"
```

## Q_BELIEF_2_s0_screened_sampled_is_precondition_of_openfe_22win_complete [open_assumption]

**Question**: Untested belief assumption `s0_screened_sampled --is_precondition_of--> openfe_22win_complete` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (claimcheck.propose, 2026-12-28T00:55:21Z): Run 6 paired 22-window OpenFE gcmc_seeded replicates of hsp90_cmpd_13__to__cmpd_17 seeded from screened 6D SPO-GCMC S0 frames on cmpd 13 and compare MBAR ddG error against the 6 crystal_retained replicates. This tests whether S0 pocket water equilibration eliminates the +6.76 kcal/mol trapped-water bias.
**Expected cost**: 1.2 GPU-hours for 6 S0 runs plus 12 GPU-hours for 6 22-window tasks on m0 Blackwell.

```toml
[[relationships]]
id = "G1_cmpd13_gcmc_seeded_reduces_mae_vs_crystal"
x = "cmpd13_paired_modes.exp_ddg_kcal"
y = "cmpd13_paired_modes.ddg_mbar_gcmc_seeded"
baseline = "cmpd13_paired_modes.ddg_mbar_crystal_retained"
kind = "correlation"
method = "mae_difference"
claimed_range = [-10.0, -2.0]
resampling_unit = "replicate_id"
```
