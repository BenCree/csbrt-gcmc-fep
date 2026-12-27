# Open Questions and Proposed Experiments: gci_flexible_pocket_and_480cyc_closure

Directory: `/home/antigravity/BenCree/csbrt-gcmc-fep/experiments/free-energy/gci_flexible_pocket_and_480cyc_closure`  
Questions: 0 open (9 answered, 9 total)

## Q_UNVERIFIABLE_CRY1_FLEX_STAGE_KNOWN_ANSWER [unverifiable]

**Question**: Claim `CRY1_FLEX_STAGE_KNOWN_ANSWER` (binomial_count) returned unverifiable: the exact 95% Clopper-Pearson CI [0.7941, 1] for the share = 1 (16 of 16 task_uid(s) pass, 0 dropped as missing; exact two-sided binomial p = 3.05e-05 against 0.5), 16 independent task_uid(s), nothing resampled straddles a bound of the claimed range [0.8, 1]; the data cannot tell which side the value is on. What cohort size, resampling unit, or estimator change would resolve it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:12:54Z): Exact 95% Clopper-Pearson CI for 16/16 CRY1 Arm 4B tasks is [0.794093, 1.0], falling 0.005907 below the pre-registered 0.80 lower bound purely by finite sample size (n=16; n>=17 is needed for LB>=0.80). Pool CRY1+CRY2 Arm 4B (n=32) or add one extra deposited PDB pair in post-staging verification rather than widening [0.8, 1.0].
**Expected cost**: 68.80 GPU-h (Arm 4B flex) + 160.00 GPU-h (Arm 4A 480-cyc) on RTX 4090

## Q_UNVERIFIABLE_CRY2_FLEX_STAGE_KNOWN_ANSWER [unverifiable]

**Question**: Claim `CRY2_FLEX_STAGE_KNOWN_ANSWER` (binomial_count) returned unverifiable: the exact 95% Clopper-Pearson CI [0.7941, 1] for the share = 1 (16 of 16 task_uid(s) pass, 0 dropped as missing; exact two-sided binomial p = 3.05e-05 against 0.5), 16 independent task_uid(s), nothing resampled straddles a bound of the claimed range [0.8, 1]; the data cannot tell which side the value is on. What cohort size, resampling unit, or estimator change would resolve it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:12:54Z): Exact 95% Clopper-Pearson CI for 16/16 CRY2 Arm 4B tasks is [0.794093, 1.0], falling 0.005907 below the pre-registered 0.80 lower bound purely by finite sample size (n=16; n>=17 is needed for LB>=0.80). Pool CRY1+CRY2 Arm 4B (n=32) or add a third deposited PDB (e.g. 7V8Z) in Arm 4B rather than widening [0.8, 1.0].
**Expected cost**: 68.80 GPU-h (Arm 4B flex) + 160.00 GPU-h (Arm 4A 480-cyc) on RTX 4090

## Q_UNVERIFIABLE_CRY1_FLEX_GUARD8_KNOWN_ANSWER [unverifiable]

**Question**: Claim `CRY1_FLEX_GUARD8_KNOWN_ANSWER` (binomial_count) returned unverifiable: the exact 95% Clopper-Pearson CI [0.7941, 1] for the share = 1 (16 of 16 task_uid(s) pass, 0 dropped as missing; exact two-sided binomial p = 3.05e-05 against 0.5), 16 independent task_uid(s), nothing resampled straddles a bound of the claimed range [0.8, 1]; the data cannot tell which side the value is on. What cohort size, resampling unit, or estimator change would resolve it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:12:55Z): All 16/16 CRY1 Arm 4B rows satisfy Guard-8 arithmetic (< 1e-6) deterministically, but binomial_count CI [0.794093, 1.0] straddles 0.80 at n=16. Re-evaluate Guard-8 over the combined Arm 4B cohort (n=32, CI [0.891119, 1.0]) or post-GPU receipts alongside Arm 4A (n=64).
**Expected cost**: 68.80 GPU-h (Arm 4B flex) + 160.00 GPU-h (Arm 4A 480-cyc) on RTX 4090

## Q_UNVERIFIABLE_CRY2_FLEX_GUARD8_KNOWN_ANSWER [unverifiable]

**Question**: Claim `CRY2_FLEX_GUARD8_KNOWN_ANSWER` (binomial_count) returned unverifiable: the exact 95% Clopper-Pearson CI [0.7941, 1] for the share = 1 (16 of 16 task_uid(s) pass, 0 dropped as missing; exact two-sided binomial p = 3.05e-05 against 0.5), 16 independent task_uid(s), nothing resampled straddles a bound of the claimed range [0.8, 1]; the data cannot tell which side the value is on. What cohort size, resampling unit, or estimator change would resolve it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:12:56Z): All 16/16 CRY2 Arm 4B rows satisfy Guard-8 arithmetic (< 1e-6) deterministically, but binomial_count CI [0.794093, 1.0] straddles 0.80 at n=16. Re-evaluate Guard-8 over the combined Arm 4B cohort (n=32, CI [0.891119, 1.0]) or post-GPU receipts alongside Arm 4A (n=64).
**Expected cost**: 68.80 GPU-h (Arm 4B flex) + 160.00 GPU-h (Arm 4A 480-cyc) on RTX 4090

## Q_BELIEF_1_flex_sidechain_active_wall_gci_supersedes_backbone_restrained_si [open_assumption]

**Question**: Untested belief assumption `flex_sidechain_active_wall_gci --supersedes--> backbone_restrained_single_frame_gci` (status: assumed). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:12:56Z): Execute Arm 4B (32 tasks, k=6 packed on RTX 4090 via cluster/LAUNCH_4090.md) comparing rigid-pocket vs Trp399/Trp417-free (k_Trp=0) 44-win x 100-cyc active-wall GCI REX, then promote F4_4B_CRY1_TRP399_FLEX_SHIFT and F4_4B_CRY2_TRP417_FLEX_SHIFT from context.pending.toml.
**Expected cost**: 68.80 GPU-h (Arm 4B flex) + 160.00 GPU-h (Arm 4A 480-cyc) on RTX 4090

## Q_BELIEF_2_arm4b_cry1_staged_manifest_depends_on_deposited_pdb_only_inputs [open_assumption]

**Question**: Untested belief assumption `arm4b_cry1_staged_manifest --depends_on--> deposited_pdb_only_inputs` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:12:57Z): All 16 CRY1 Arm 4B tasks pass strict PDB-only allowlist (6KX4, 7DLI), SHA-256 pinning, and 44-window checks; resolve the n=16 Clopper-Pearson lower bound by adjudicating over the pooled Arm 4B 32-task manifest after launchcheck passes on RTX 4090.
**Expected cost**: 68.80 GPU-h (Arm 4B flex) + 160.00 GPU-h (Arm 4A 480-cyc) on RTX 4090

## Q_BELIEF_3_arm4b_cry2_staged_manifest_depends_on_deposited_pdb_only_inputs [open_assumption]

**Question**: Untested belief assumption `arm4b_cry2_staged_manifest --depends_on--> deposited_pdb_only_inputs` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:12:58Z): All 16 CRY2 Arm 4B tasks pass strict PDB-only allowlist (4I6E, 7EJ9), SHA-256 pinning, and 44-window checks; resolve the n=16 Clopper-Pearson lower bound by adjudicating over the pooled Arm 4B 32-task manifest after launchcheck passes on RTX 4090.
**Expected cost**: 68.80 GPU-h (Arm 4B flex) + 160.00 GPU-h (Arm 4A 480-cyc) on RTX 4090

## Q_BELIEF_4_hysteresis_closes_at_480cyc_depends_on_spo_gcmc_480cyc_44win [open_assumption]

**Question**: Untested belief assumption `hysteresis_closes_at_480cyc --depends_on--> spo_gcmc_480cyc_44win` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:12:59Z): Execute Arm 4A (32 tasks, k=4 packed on RTX 4090 via cluster/LAUNCH_4090.md) across EV-A71 HS001, CRY1 7DLI, and CRY2 7V8Z, then promote F4_4A_H1_480CYC_HYSTERESIS_CLOSES ([-0.5, 0.5] kcal/mol) and F4_4A_WALL_LEAK_LOW_B_CONTROL (< 0.10 waters) from context.pending.toml.
**Expected cost**: 68.80 GPU-h (Arm 4B flex) + 160.00 GPU-h (Arm 4A 480-cyc) on RTX 4090

## Q_BELIEF_5_flex_trp_shifts_gci_rank_depends_on_flex_sidechain_active_wall_g [open_assumption]

**Question**: Untested belief assumption `flex_trp_shifts_gci_rank --depends_on--> flex_sidechain_active_wall_gci` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:12:59Z): After Arm 4B RTX 4090 receipts pass Guard-8 and two-sided receipt verification, compute paired Trp399/Trp417-free minus rigid-pocket GCI shifts and adjudicate F4_4B_CRY1_TRP399_FLEX_SHIFT and F4_4B_CRY2_TRP417_FLEX_SHIFT (sign_flip_mean, family gci_f4) from context.pending.toml.
**Expected cost**: 68.80 GPU-h (Arm 4B flex) + 160.00 GPU-h (Arm 4A 480-cyc) on RTX 4090
