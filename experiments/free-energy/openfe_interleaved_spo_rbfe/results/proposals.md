# Open Questions and Proposed Experiments: openfe_interleaved_spo_rbfe

Directory: `/home/antigravity/BenCree/csbrt-gcmc-fep/experiments/free-energy/openfe_interleaved_spo_rbfe`  
Questions: 0 open (2 answered, 2 total)

## Q_BELIEF_1_hsp90_w903_clash_resolved_depends_on_interleaved_spo_hrex [open_assumption]

**Question**: Untested belief assumption `hsp90_w903_clash_resolved --depends_on--> interleaved_spo_hrex` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:14:19Z): Execute Stage 3A on RTX 4090 (data/hsp90_39_tasks.csv: 13 real Hsp90 3RLP edges x 3 reps = 39 tasks, masked active-wall SPO-GCMC interleaved inside OpenFE 1.10.0 HREX, adaptive lambda targeting BP4 >= 0.30, 22 initial windows on cmpd_9->cmpd_7 and cmpd_9->cmpd_8, W903 occupancy/clash tracking on cmpd_13->cmpd_17), then promote context.pending.toml claims F3_H1..F3_P_pool_se into context.toml.
**Expected cost**: 156.0 GPU-h (3RLP 2.5ns) + 192.0 GPU-h (CRY1/2 2.5ns) on RTX 4090; 2x at 5ns

## Q_BELIEF_2_cry1_cry2_isoform_ddg_ranked_depends_on_interleaved_spo_hrex [open_assumption]

**Question**: Untested belief assumption `cry1_cry2_isoform_ddg_ranked --depends_on--> interleaved_spo_hrex` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:14:20Z): Execute Stage 3B on RTX 4090 (data/cry1_24_tasks.csv + data/cry2_24_tasks.csv: 8 CRY1 edges around KL001/cry1_7dli + 8 CRY2 edges around SHP656/cry2_7v8z,7ej9 = 16 neutral PDB-only edges x 3 reps = 48 tasks, masked active-wall SPO-GCMC interleaved inside OpenFE 1.10.0 HREX), then promote context.pending.toml claims F3_H4..F3_P_pool_check_cry_replicates into context.toml.
**Expected cost**: 156.0 GPU-h (3RLP 2.5ns) + 192.0 GPU-h (CRY1/2 2.5ns) on RTX 4090; 2x at 5ns
