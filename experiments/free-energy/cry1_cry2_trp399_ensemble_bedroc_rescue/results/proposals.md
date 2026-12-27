# Open Questions and Proposed Experiments: cry1_cry2_trp399_ensemble_bedroc_rescue

Directory: `/home/antigravity/BenCree/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_trp399_ensemble_bedroc_rescue`  
Questions: 0 open (2 answered, 2 total)

## Q_BELIEF_1_trp399_rotamer_ensemble_score_rescues_ranking_errors_of_dry_dock [open_assumption]

**Question**: Untested belief assumption `trp399_rotamer_ensemble_score --rescues_ranking_errors_of--> dry_docking_bedroc20_baseline` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:13:34Z): Execute F2 4-state Trp399/Trp417 rotamer-basin ensemble cross-docking (6LUE/7V8Z, 6KX4/4I6E, 7DLI/7EJ9, 6KX7/6KX8) with 0.8 ns SPO side-chain relaxation (1,008 tasks packed k=6 into 168 batches) and MACE-POLAR-1M/UMA scoring on RTX 4090 per cluster/LAUNCH_4090.md, then move context.pending.toml claims verbatim into context.toml without pooling CRY1 and CRY2.
**Expected cost**: 82.80 GPU-h (~3.5 d on 1x RTX 4090 / ~20.7 h on 4x RTX 4090)

```toml
[[relationships]]
id = "F2_CRY1_BEDROC20_ENSEMBLE_MINUS_DRY"
x = "f2_cry1_ensemble_scores.is_holo_active"
y = "f2_cry1_ensemble_scores.ensemble_mace_uma_score"
baseline = "f2_cry1_ensemble_scores.dry_docking_score"
kind = "correlation"
method = "bedroc_difference"
alpha = 20.0
claimed_range = [0.0, 1.0]
family = "trp_ensemble_f2"
resampling_unit = "cluster_id"
```

## Q_BELIEF_2_ensemble_rescues_cry1_bedroc20_vs_dry_depends_on_trp399_rotamer_ [open_assumption]

**Question**: Untested belief assumption `ensemble_rescues_cry1_bedroc20_vs_dry --depends_on--> trp399_rotamer_ensemble_score` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:13:35Z): Aggregate all 168 completed RTX 4090 batch receipts into single-isoform tables data/f2_cry1_ensemble_scores_129.csv and data/f2_cry2_ensemble_scores_123.csv, confirm Guard-8 wall_seconds * gres_gpu / 3600 reconciliation, and adjudicate F2_CRY1_BEDROC20_ENSEMBLE_MINUS_DRY plus F2_CRY1_ROC_AUC_ENSEMBLE_MINUS_DRY alongside heavy-atom size controls and self-copy known answers from context.pending.toml.
**Expected cost**: 82.80 GPU-h (~3.5 d on 1x RTX 4090 / ~20.7 h on 4x RTX 4090)

```toml
[[relationships]]
id = "F2_CRY1_ROC_AUC_ENSEMBLE_MINUS_DRY"
x = "f2_cry1_ensemble_scores.is_holo_active"
y = "f2_cry1_ensemble_scores.ensemble_mace_uma_score"
baseline = "f2_cry1_ensemble_scores.dry_docking_score"
kind = "correlation"
method = "roc_auc_difference"
claimed_range = [0.0, 1.0]
family = "trp_ensemble_f2"
resampling_unit = "cluster_id"
```
