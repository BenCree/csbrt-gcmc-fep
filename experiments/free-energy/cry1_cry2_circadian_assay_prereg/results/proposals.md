# Open Questions and Proposed Experiments: cry1_cry2_circadian_assay_prereg

Directory: `/home/antigravity/BenCree/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_circadian_assay_prereg`  
Questions: 0 open (2 answered, 2 total)

## Q_BELIEF_1_per2_dluc_activity_measured_depends_on_assay_panel_16_staged [open_assumption]

**Question**: Untested belief assumption `per2_dluc_activity_measured --depends_on--> assay_panel_16_staged` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:10:36Z): Execute blinded wet-lab Per2-dLuc circadian reporter, CRY1-FLAG3 stabilization, and orthogonal DSF/SPR assays across all 16 pre-registered CRY1/CRY2 slots (12 ITbM leads, KL001/SHP656 positive controls, 2 top-ranked extras, matched DMSO_0.1pct vehicle); unblind after QC and adjudicate context.pending.toml claims W1-W5.
**Expected cost**: 0.00 GPU-h (wet-lab / CPU only)

```toml
[[relationships]]
id = "W1_per2_dluc_hit_rate_over_panel"
family = "wetlab_panel"
x = "wetlab_per2_dluc_16.period_shift_active_ok"
y = "wetlab_per2_dluc_16.period_shift_active_ok"
kind = "value"
method = "binomial_count"
claimed_range = [0.25, 1.0]
p_null = 0.1
resampling_unit = "assay_slot_id"
```

## Q_BELIEF_2_cocrystal_wa1_wa2_verified_depends_on_displacement_ruler [open_assumption]

**Question**: Untested belief assumption `cocrystal_wa1_wa2_verified --depends_on--> displacement_ruler` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:10:37Z): Solve X-ray co-crystal structures for prioritized active candidates against CRY1 (7DLI) and CRY2 (7V8Z), measure non-superposed WA1/WA2 anchor water oxygen displacements using the validated measure_coordinate_displacement_A ruler (verified by COORDINATE_OFFSET_KNOWN_ANSWER), and adjudicate context.pending.toml claims W6-W7.
**Expected cost**: 0.00 GPU-h (wet-lab / CPU only)

```toml
[[relationships]]
id = "W6_cocrystal_wa1_wa2_preserved"
family = "wetlab_panel"
x = "wetlab_cocrystal_qc_16.wa1_wa2_preserved_ok"
y = "wetlab_cocrystal_qc_16.wa1_wa2_preserved_ok"
kind = "value"
method = "binomial_count"
claimed_range = [0.5, 1.0]
p_null = 0.25
resampling_unit = "assay_slot_id"
```
