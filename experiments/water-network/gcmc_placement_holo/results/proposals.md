# Open Questions and Proposed Experiments: gcmc_placement_holo

Directory: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/gcmc_placement_holo`  
Questions: 0 open (3 answered, 3 total)

## Q_UNVERIFIABLE_P58_HOL_P1_gcmc_beats_plain_md_f1_sign_test [unverifiable]

**Question**: Claim `P58_HOL_P1_gcmc_beats_plain_md_f1_sign_test` (sign_test) returned unverifiable: the 95% CI [0.3636, 0.9091] for sign_test = 0.6364 (7 of 11 receptor(s) are the event, exact two-sided binomial p = 0.549 against 0.5), resampling 11 receptor(s) straddles a bound of the claimed range [0.5, 1]; the data cannot tell which side the value is on. What cohort size, resampling unit, or estimator change would resolve it?

**Proposed experiment** (stage2_holo_adjudicator, 2026-12-28T00:50:11Z): Repeat paired holo SPO-GCMC versus plain NPT MD from pocket-desolvated starting boxes (delete_initial_waters = True inside 8.0 A after 40 ps NPT) across an expanded >= 60-receptor HiQBind holo cohort (resolution <= 2.0 A, >= 1 buried bridging crystal water) so initial tleap bulk solvation cannot mask occluded-site water recovery.
**Expected cost**: ~64 GPU-h on thira (360 tasks packed at K = 3 per GPU)

```toml
[[relationships]]
id = "P59_DRY_HOL_P1_gcmc_beats_plain_md_desolvated_sign_test"
x = "dry_holo_f1.d_gcmc_minus_md_1p4A"
y = "dry_holo_f1.d_gcmc_minus_md_1p4A"
kind = "value"
method = "sign_test"
event = "positive"
claimed_range = [0.60, 1.0]
resampling_unit = "receptor"
```

## Q_UNVERIFIABLE_P58_HOL_P3_gcmc_minus_md_f1_1p4A_paired [unverifiable]

**Question**: Claim `P58_HOL_P3_gcmc_minus_md_f1_1p4A_paired` (sign_flip_mean) returned unverifiable: the 95% CI [-0.06593, 0.1137] for sign_flip_mean = 0.02773 (exact two-sided sign-flip p = 0.5566 across 4096 sign patterns, p_floor = 0.000488, min_units_required = 6 at p_alpha = 0.05), resampling 12 receptor(s) straddles a bound of the claimed range [0.02, 1]; the data cannot tell which side the value is on. What cohort size, resampling unit, or estimator change would resolve it?

**Proposed experiment** (stage2_holo_adjudicator, 2026-12-28T00:50:12Z): Stratify crystallographic waters by burial (pocket SASA < 10 A^2) and run paired pocket-desolvated (delete_initial_waters = True) SPO-GCMC versus plain NPT MD across >= 60 HiQBind holo complexes to narrow the paired 1.4 A F1 95% CI half-width from +/-0.09 to +/-0.04.
**Expected cost**: ~64 GPU-h on thira (shared with P59_DRY_HOL_P1)

```toml
[[relationships]]
id = "P59_DRY_HOL_P3_gcmc_minus_md_buried_f1_1p4A"
x = "dry_holo_f1.d_gcmc_minus_md_buried_1p4A"
y = "dry_holo_f1.d_gcmc_minus_md_buried_1p4A"
kind = "value"
method = "sign_flip_mean"
claimed_range = [0.05, 1.0]
resampling_unit = "receptor"
```

## Q_UNVERIFIABLE_P58_HOL_SENS1_gcmc_minus_md_f1_1p0A_paired [unverifiable]

**Question**: Claim `P58_HOL_SENS1_gcmc_minus_md_f1_1p0A_paired` (sign_flip_mean) returned unverifiable: the 95% CI [-0.01701, 0.07255] for sign_flip_mean = 0.03027 (exact two-sided sign-flip p = 0.2178 across 4096 sign patterns, p_floor = 0.000488, min_units_required = 6 at p_alpha = 0.05), resampling 12 receptor(s) straddles a bound of the claimed range [0.02, 1]; the data cannot tell which side the value is on. What cohort size, resampling unit, or estimator change would resolve it?

**Proposed experiment** (stage2_holo_adjudicator, 2026-12-28T00:50:12Z): Evaluate tight-radius 1.0 A paired Hungarian F1 difference on the same >= 60-receptor pocket-desolvated HiQBind holo benchmark (resolution <= 2.0 A, B < 30 A^2) where +/-0.02 F1 precision is resolvable.
**Expected cost**: 0.00 additional GPU-h (post-processed from P59_DRY_HOL trajectories)

```toml
[[relationships]]
id = "P59_DRY_HOL_SENS1_gcmc_minus_md_f1_1p0A"
x = "dry_holo_f1.d_gcmc_minus_md_1p0A"
y = "dry_holo_f1.d_gcmc_minus_md_1p0A"
kind = "value"
method = "sign_flip_mean"
claimed_range = [0.03, 1.0]
resampling_unit = "receptor"
```
