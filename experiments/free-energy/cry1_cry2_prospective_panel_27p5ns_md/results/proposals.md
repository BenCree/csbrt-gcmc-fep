# Open Questions and Proposed Experiments: cry1_cry2_prospective_panel_27p5ns_md

Directory: `/home/antigravity/BenCree/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_prospective_panel_27p5ns_md`  
Questions: 0 open (2 answered, 2 total)

## Q_BELIEF_1_pareto_leads_retain_pose_27p5ns_depends_on_prospective_48_panel_ [open_assumption]

**Question**: Untested belief assumption `pareto_leads_retain_pose_27p5ns --depends_on--> prospective_48_panel_27p5ns` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:12:07Z): Execute the staged 5.0 ns k=4 packed explicit-water pre-gate followed by the 27.5 ns k=2 packed-to-unpacked coupled SPO-GCMC+MD campaign across all 16 PDB-only CRY1/CRY2 complexes x 3 independent SPO seeds (48 runs) per cluster/LAUNCH_4090.md, excluding host g0, then promote context.pending.toml claims once all 48 receipts pass jobreg.py verify.
**Expected cost**: 20.16 GPU-h (5 ns gate) + 117.6-162.2 GPU-h (27.5 ns full) on RTX 4090

```toml
[[relationships]]\nid = "F1_FULL27P5_POSE_RETENTION_2P5A"\nfamily = "f1_panel_27p5ns"\nx = "panel_27p5ns_trajectories_48.pose_retained_2p5A_ok"\ny = "panel_27p5ns_trajectories_48.pose_retained_2p5A_ok"\nkind = "value"\nmethod = "binomial_count"\nclaimed_range = [0.45, 1.0]\nresampling_unit = "complex_id"
```

## Q_BELIEF_2_spo_hydrated_beats_dry_rmsd_depends_on_prospective_48_panel_27p5 [open_assumption]

**Question**: Untested belief assumption `spo_hydrated_beats_dry_rmsd --depends_on--> prospective_48_panel_27p5ns` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:12:07Z): Run paired SPO-hydrated vs dry-emptied 27.5 ns trajectories across the same 16 PDB-only CRY1/CRY2 complexes (8 CRY1 + 8 CRY2) on matched RTX 4090 hardware per cluster/LAUNCH_4090.md, compute receptor-aligned non-superposing ligand heavy-atom RMSD and ProLIF IFP Tanimoto retention per complex, and promote the sign_flip_mean claims from context.pending.toml.
**Expected cost**: 20.16 GPU-h (5 ns gate) + 117.6-162.2 GPU-h (27.5 ns full) on RTX 4090

```toml
[[relationships]]\nid = "F1_FULL27P5_HYDRATED_VS_DRY_RMSD"\nfamily = "f1_panel_27p5ns"\nx = "panel_27p5ns_paired_spo_vs_dry_16.dry_minus_spo_rmsd_A"\ny = "panel_27p5ns_paired_spo_vs_dry_16.dry_minus_spo_rmsd_A"\nkind = "value"\nmethod = "sign_flip_mean"\nclaimed_range = [0.10, 3.0]\nresampling_unit = "complex_id"
```
