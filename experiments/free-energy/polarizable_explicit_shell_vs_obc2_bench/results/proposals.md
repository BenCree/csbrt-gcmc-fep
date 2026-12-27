# Open Questions and Proposed Experiments: polarizable_explicit_shell_vs_obc2_bench

Directory: `/home/antigravity/BenCree/csbrt-gcmc-fep/experiments/free-energy/polarizable_explicit_shell_vs_obc2_bench`  
Questions: 0 open (1 answered, 1 total)

## Q_BELIEF_1_explicit_shell_beats_obc2_on_waterset_depends_on_explicit_6a_she [open_assumption]

**Question**: Untested belief assumption `explicit_shell_beats_obc2_on_waterset --depends_on--> explicit_6a_shell_polarizable` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:10:43Z): Execute cluster/LAUNCH_4090.md on RTX 4090 nodes j0/j1 (94 complexes x 20-frame SPO-GCMC + MACE-POLAR-1M and UMA explicit 6.0 angstrom shell cluster subtraction, excluding 6 quarantined non-PDB structures), verify Guard-8 receipts and 500 A asymptote leak checks, then promote context.pending.toml (family = explicit_shell_f5) into context.toml and re-run snakemake -c1.
**Expected cost**: 16.40 GPU-h (~16.4 h on 1x RTX 4090 / ~4.1 h on 4x RTX 4090)

```toml
[[relationships]]
id = "F5_H1_mace_polar_explicit_shell_spearman_beats_obc2"
family = "explicit_shell_f5"
x = "waterset_76_postgpu_scores.exp_dg_kcal"
y = "waterset_76_postgpu_scores.mace_polar_shell_6a_dg_kcal"
baseline = "waterset_76_postgpu_scores.mace_polar_obc2_dg_kcal"
kind = "correlation"
method = "spearman_difference"
claimed_range = [0.0, inf]
resampling_unit = "complex_id"
```
