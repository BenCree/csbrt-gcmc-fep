# polarizable_explicit_shell_vs_obc2_bench (`F5`)

Pre-GPU Claimcheck staging repository for **F5**: replacing mismatched single-frame continuum `OBC2` radii with 20-frame SPO-GCMC explicit `6.0 Å` hydration-shell `MACE-POLAR-1M` and `UMA` cluster subtraction across **94 complexes**:

- **76 `water_set` complexes** across 8 targets (`brd4` = 8, `chk1` = 13, `hsp90_kung` = 11, `hsp90_woodhead` = 4, `scyt_dehyd` = 7, `taf12` = 8, `thrombin` = 21, `urokinase` = 4) read strictly read-only from `../water_regime_atlas/data/waterset_targets.csv` and `waterset_edges.csv`.
- **18 deposited RCSB PDB CRY1/CRY2 entries** (10 CRY1: `6KX4, 7D0M, 6KX5, 6KX6, 6KX7, 6LUE, 7D19, 7D1C, 7DLI, 7WVA`; 8 CRY2: `4I6E, 7D0N, 4I6G, 4MLP, 6KX8, 7EJ9, 7V8Y, 7V8Z`) read strictly read-only from `../../../deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` (`verified_structures_24.csv`), excluding all 6 quarantined non-PDB structures (`an139`, `an174`, `tboc`, `h08`).

No MD or QM energies are fabricated in this staging stage. Only primary-source metadata, explicit `6.0 Å` shell settings, collision-free deterministic RNG seeds, Guard-8 RTX 4090 budgets, two-sided defect/clean controls, and PDB fixed-column `+2.50 Å` rigid translation offset recovery checks are staged here.

## RTX 4090 Budget (Guard-8)

- 20-frame SPO-GCMC sampling: `94 × 0.15 GPU-h = 14.10 GPU-h`
- `MACE-POLAR-1M` + `UMA` explicit `6.0 Å` shell batch: `2.30 GPU-h`
- Total planned budget: **`16.40 GPU-h`** (`~16.4 h` on 1× RTX 4090, `~4.1 h` on 4× RTX 4090, `~2.1 h` on 8× RTX 4090)
- Formula: `gpu_hours = wall_seconds * gres_gpu / (3600 * k_packed)`

See [cluster/LAUNCH_4090.md](cluster/LAUNCH_4090.md) for `jobreg.py submit` and `claimcheck.launchcheck --after 60 --early` commands targeting `j0`/`j1`, and [context.pending.toml](context.pending.toml) for pre-registered post-GPU claims (`family = "explicit_shell_f5"`).

## Reproduce & Verify

```bash
python3 -m claimcheck.validate . --check
snakemake -n && snakemake -c1
python3 -m claimcheck.scrutiny . --check
python3 -m claimcheck.grading . --check
python3 /home/antigravity/BenCree/claimcheck/check_bestpractices.py --paper multi_agent_research --root .
pytest -q tests
```

## Layout

- `Snakefile` — portable staging and shared `claimcheck.workflow` rules
- `context.toml` — pre-registered staging/control claims, units, `[belief]` graph, and `[research]` schema
- `context.pending.toml` — pre-registered post-GPU `spearman_difference`, `mae_difference`, and 3-body `delta3` claims
- `cluster/LAUNCH_4090.md` — RTX 4090 (`j0`/`j1`) launch and early liveness guide
- `scripts/stage_waterset_shells.py` — stages `data/waterset_76_shells.csv` (`sa_waterset_shells`)
- `scripts/stage_cry_shells.py` — stages `data/cry_18_shells.csv` (`sa_cry_shells`)
- `scripts/stage_controls.py` — stages `data/planted_shell_defects_8.csv`, `data/clean_shell_fixtures_8.csv`, `data/offset_ka_8.csv` (`sa_controls`)
- `research/plan.md` & `research/subagents.jsonl` — orchestrator-worker plan and wave-1 delegation briefs
- `tests/test_explicit_shell_bench.py` — invariant and regression tests
