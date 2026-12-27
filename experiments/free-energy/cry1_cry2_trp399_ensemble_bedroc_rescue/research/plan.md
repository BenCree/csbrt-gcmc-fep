# Research Plan: cry1_cry2_trp399_ensemble_bedroc_rescue

> Schema: `anthropic-multi-agent-research-v1` · Source: https://www.anthropic.com/research/multi-agent-research-system
> Persist the plan here before spawning subagents so context truncation (>200k tokens)
> never loses the strategy, boundaries, or pre-registered hypotheses.

## Research Question & Effort Tier

- **Question:** Does 4-state `Trp399`/`Trp417` rotamer-basin ensemble cross-docking (`Trp-in`: `6LUE`/`7V8Z`; `Trp-mid`: `6KX4`/`4I6E`; `Trp-out`: `7DLI`/`7EJ9`; `flipped-chi2`: `6KX7`/`6KX8`) followed by `0.8 ns` SPO side-chain relaxation and `MACE-POLAR-1M`/`UMA` rescoring rescue `BEDROC20` (`alpha = 20.0`) and `ROC-AUC` relative to dry docking and heavy-atom size across `129` CRY1 and `123` CRY2 Butina clusters?
- **Effort tier:** `complex` (5 disjoint Wave-1 subagents across 4 independent rotamer basins + 1 two-sided control/KA validator, `wave_size = 5`, `max_tool_calls = 20`).
- **Token economics:** Parallel fan-out keeps each basin's staging script, primary-source metadata verification, and CSV manifest completely disjoint and independently verifiable; staging and claimcheck verification cost `0.00 GPU-h`, while the prospective RTX 4090 campaign budgets `82.80 GPU-h`.

## Pre-Registered Lab-Book Plan

1. **Question & decision rule:** Pre-registered post-GPU paired `bedroc_difference` (`alpha = 20.0`) and `roc_auc_difference` claims (`family = "trp_ensemble_f2"`) live verbatim in `context.pending.toml` prior to any RTX 4090 run. Locally, staging passes only if all 4 basin CSVs contain `252/252` verified tasks (`1,008` total, unique seeds, strictly deposited RCSB receptors, Guard-8 `gpu_hours` reconciled), all `8` planted defective fixtures are refused, all `8` clean fixtures pass, the `+2.50 angstrom` antipodal PDB-precision tip offset is recovered, and the `N(0,1)` null control stays inside `[-0.75, 0.75]`.
2. **Files, rows & independent unit (`resampling_unit`):**
   - `data/basin_in_252.csv`: `252` rows (`129` CRY1 on `6LUE` + `123` CRY2 on `7V8Z`), `resampling_unit = "cluster_id"` / `"task_id"`.
   - `data/basin_mid_252.csv`: `252` rows (`129` CRY1 on `6KX4` + `123` CRY2 on `4I6E`), `resampling_unit = "cluster_id"` / `"task_id"`.
   - `data/basin_out_252.csv`: `252` rows (`129` CRY1 on `7DLI` + `123` CRY2 on `7EJ9`), `resampling_unit = "cluster_id"` / `"task_id"`.
   - `data/basin_chi2_252.csv`: `252` rows (`129` CRY1 on `6KX7` + `123` CRY2 on `6KX8`), `resampling_unit = "cluster_id"` / `"task_id"`.
   - `data/planted_ensemble_bad_8.csv`, `data/clean_ensemble_fixtures_8.csv`, `data/chi_offset_ka_8.csv`: `8` rows each, `resampling_unit = "fixture_id"`.
   - Primary source caveat recorded transparently: `cry2_crystals_8.csv` labels `7EJ9` (`TH301`, `527.11 A^3`) as `Trp417-in`; `source_trp_rotamer` preserves that literal annotation while `rotamer_basin` records `Trp-out` for the F2 panel. Two CRY1 ligand clusters (`butina_c4625`, `butina_c4626`) are tagged `internal_xstal_pending_rcsb_ligand` while zero quarantined crystal receptors are used.
3. **Method & estimator choices:** `binomial_count` (`p_null = 0.5`) for staging completeness, Guard-8 `gpu_hours_reconciled_ok`, RCSB-only receptor check, planted-defect refusal, and clean-fixture acceptance; `mean` for `TIP_OFFSET_KNOWN_ANSWER` (`claimed = 2.50` angstrom) and `RANDOM_GAUSSIAN_NULL_CONTROL` (`[-0.75, 0.75]`); prospective `bedroc_difference` (`alpha = 20.0`) and `roc_auc_difference` (`family = "trp_ensemble_f2"`) in `context.pending.toml`.
4. **Named controls:** `STAGE_*_COMPLETENESS_KNOWN_ANSWER`, `STAGE_*_GPU_HOURS_GUARD8`, `STAGE_IN_RCSB_ONLY_CONTROL`, `TIP_OFFSET_KNOWN_ANSWER`, `PLANTED_BAD_REFUSED_CONTROL`, `CLEAN_FIXTURES_PASS_KNOWN_ANSWER`, and `RANDOM_GAUSSIAN_NULL_CONTROL`.
5. **Units & sign conventions:** `angstrom` (distances/resolution; higher = larger offset), `degree` (dihedrals), `angstrom^3` (cavity volume), `ns` (MD duration), `s` (wall time), `GPU-h` (compute budget), `count` (packing factor), `boolean` (`1` = pass / active / falsely accepted), `identifier` (IDs/seeds), `1` (dimensionless null draws).
6. **Expected cost:** `1,008` ensemble tasks packed `k = 6` (`168` batches) at `0.8 ns` SPO side-chain relax (`806.4 ns` total) + `MACE-POLAR-1M`/`UMA` scoring = `82.80 GPU-h` on RTX 4090 (`~3.5 d` on 1× RTX 4090, `~20.7 h` on 4× RTX 4090, `~10.4 h` on 8× RTX 4090).

## Subagent Decomposition & Disjoint Boundaries

| id | wave | effort_tier | objective | output_format | tools_and_sources | owned_paths | excluded_paths | max_tool_calls |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `sa_trp_in` | 1 | `complex` | Stage 252 `Trp-in` tasks (`6LUE`/`7V8Z`), unique seeds `410000..410251`, `k=6`, `0.8 ns`, Guard-8 `20.70 GPU-h` | Python script + 30-col CSV (252 rows, 0 empty/NaN) | `deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` (read-only) | `scripts/stage_basin_in.py`, `data/basin_in_252.csv` | all other 4 subagents' paths | 20 |
| `sa_trp_mid` | 1 | `complex` | Stage 252 `Trp-mid` tasks (`6KX4`/`4I6E`), unique seeds `420000..420251`, `k=6`, `0.8 ns`, Guard-8 `20.70 GPU-h` | Python script + 30-col CSV (252 rows, 0 empty/NaN) | `deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` (read-only) | `scripts/stage_basin_mid.py`, `data/basin_mid_252.csv` | all other 4 subagents' paths | 20 |
| `sa_trp_out` | 1 | `complex` | Stage 252 `Trp-out` tasks (`7DLI`/`7EJ9`), unique seeds `430000..430251`, `k=6`, `0.8 ns`, Guard-8 `20.70 GPU-h` | Python script + 30-col CSV (252 rows, 0 empty/NaN) | `deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` (read-only) | `scripts/stage_basin_out.py`, `data/basin_out_252.csv` | all other 4 subagents' paths | 20 |
| `sa_trp_chi2` | 1 | `complex` | Stage 252 `flipped-chi2` tasks (`6KX7`/`6KX8`), unique seeds `440000..440251`, `k=6`, `0.8 ns`, Guard-8 `20.70 GPU-h` | Python script + 30-col CSV (252 rows, 0 empty/NaN) | `deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` (read-only) | `scripts/stage_basin_chi2.py`, `data/basin_chi2_252.csv` | all other 4 subagents' paths | 20 |
| `sa_belief_controls` | 1 | `complex` | Build shared fixture validator, 8 planted bad fixtures, 8 clean RCSB fixtures, and `+2.50 angstrom` antipodal PDB-precision tip offset KA | Python script + 3 CSVs (8 rows each, 0 empty/NaN) | `claimcheck` validator conventions, RCSB F2 template panel | `scripts/stage_controls.py`, `data/planted_ensemble_bad_8.csv`, `data/clean_ensemble_fixtures_8.csv`, `data/chi_offset_ka_8.csv` | all other 4 subagents' paths | 20 |

## Phase Summaries & Checkpoints

- **Wave 0 (Init):** Initialized directory with `[research]` schema (`anthropic-multi-agent-research-v1`), inspected primary source CSVs inside `deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` (verified `129` CRY1 Butina clusters in `cry1_13crystal_ablation_screen.csv` and `123` CRY2 Butina clusters in `cry2_5crystal_retrospective_screen.csv`).
- **Wave 1 (Staging & Controls):** All 5 disjoint subagents completed and persisted non-empty scripts and CSVs (`1,008` unique tasks across `168` `k = 6` batches, `1,008` unique seeds, `82.80 GPU-h` planned, `0/8` bad fixtures accepted, `8/8` clean fixtures accepted, `+2.50 angstrom` antipodal offset mean `2.500055 angstrom`).
- **Wave 2 (Claimcheck Adjudication & Supersession):** Configured `context.toml` (with `trp399_rotamer_ensemble_score --supersedes--> rigid_0p85_crossdock_shyd` and `status = "untested"` prospective claim `ensemble_rescues_cry1_bedroc20_vs_dry`), `context.pending.toml`, `cluster/LAUNCH_4090.md`, `Snakefile`, and `tests/test_trp399_ensemble_rescue.py`; adjudicated via `snakemake -c1` with durable `.snakemake/metadata/` checkpoints.

## Citation & End-State Verification Checklist

- [x] Every `[[relationships]]` block has `[relationships.evidence]` with `source`, `locator`, and `extracted_by` pointing at a primary source or exact rule/file.
- [x] All 7 datasets are `origin = "computed"` from reproducible scripts reading the archived primary deliverable zip (`0` manual datasets with missing sha256).
- [x] Both `_CONTROL` and `_KNOWN_ANSWER` claims are registered (`PLANTED_BAD_REFUSED_CONTROL`, `RANDOM_GAUSSIAN_NULL_CONTROL`, `STAGE_IN_RCSB_ONLY_CONTROL`, `CLEAN_FIXTURES_PASS_KNOWN_ANSWER`, `TIP_OFFSET_KNOWN_ANSWER`, `STAGE_*_COMPLETENESS_KNOWN_ANSWER`).
- [x] `python3 -m claimcheck.validate . --check` exits 0.
- [x] `snakemake -n && snakemake -c1` completes with `.snakemake/metadata` checkpoints and builds `results/claims.json`, `results/belief.json`, `results/croissant.json`, `results/graph.ttl`, and `results/dcat.ttl`.
- [x] `python3 -m claimcheck.scrutiny . --check` exits 0 with zero unresolved defects or warnings.
- [x] `python3 -m claimcheck.grading .` verifies quotable outputs and `results/graph.ttl`.
- [x] `python3 check_bestpractices.py --paper multi_agent_research --root .` achieves 12/12 PASS.
