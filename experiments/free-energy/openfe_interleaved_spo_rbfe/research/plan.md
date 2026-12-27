# Research Plan: openfe_interleaved_spo_rbfe

> Schema: `anthropic-multi-agent-research-v1` · Source: https://www.anthropic.com/research/multi-agent-research-system
> Persist the plan here before spawning subagents so context truncation (>200k tokens)
> never loses the strategy, boundaries, or pre-registered hypotheses.

## Research Question & Effort Tier

- **Question:** Does interleaving masked active-wall `SPO-GCMC` inside `OpenFE 1.10.0` HREX lambda windows with an adaptive lambda schedule targeting `BP4 >= 0.30` swap acceptance satisfy every pre-GPU interface, staging, seed-isolation, zero-charge-change, PDB-only, Guard-8 GPU-hour reconciliation, known-answer, and planted-defect control gate across Stage 3A Hsp90 `3RLP` (13 real edges × 3 replicates = 39 tasks) and Stage 3B prospective CRY1/CRY2 isoform-selectivity star maps (8 CRY1 + 8 CRY2 = 16 edges × 3 replicates = 48 tasks), while pre-registering the post-GPU hypotheses that resolve the static `W903` clash on `cmpd_13 -> cmpd_17` and raise `BP4` swap acceptance above `0.30`?
- **Effort tier:** `complex` (5 disjoint Wave-1 subagents, `wave_size = 5`, `max_tool_calls = 20` per subagent, budget `10..25` tool calls per subagent declared in `context.toml`).
- **Token economics:** Decomposing hook specification, Hsp90 13-edge staging, CRY1 8-edge staging, CRY2 8-edge staging, and fail-closed/known-answer controls into 5 strictly disjoint parallel workers isolates primary-source reads and artifact creation cleanly with filesystem handoff.

## Pre-Registered Lab-Book Plan

1. **Question & decision rule:** Pre-GPU gate confirms that all 87 staged RBFE tasks (39 Hsp90 `3RLP` + 24 CRY1 `cry1_7dli` + 24 CRY2 `cry2_7v8z`/`cry2_7ej9`), all 12 hook contract items, 8/8 planted defective specs refused (`falsely_accepted = 0`), 8/8 clean specs accepted (`accepted_ok = 1`), 8/8 synthetic 3-edge cycle closures equal `0.0 kcal/mol`, 8/8 synthetic rigid frame offsets recover `+2.50 angstrom`, and seeded Gaussian null control lies inside `[-0.75, 0.75]`. Post-GPU hypotheses are strictly deferred to `context.pending.toml` with zero fabricated RBFE ΔΔG values.
2. **Files, rows & independent unit (`resampling_unit`):**
   - `data/hook_contract_12.csv` (12 rows, `resampling_unit = "contract_id"`) — masked active-wall `SPO-GCMC` inside `OpenFE 1.10.0` HREX contract against read-only `csbrt/`.
   - `data/hsp90_39_tasks.csv` (39 rows = 13 real `3RLP` edges × 3 reps, `resampling_unit = "task_id"`) — ring-breaking `22`-window flags on `cmpd_9 -> cmpd_7` and `cmpd_9 -> cmpd_8`, `W903` site tracking on `cmpd_13 -> cmpd_17`.
   - `data/cry1_24_tasks.csv` (24 rows = 8 CRY1 star-map edges around `KL001` on `cry1_7dli` × 3 reps, `resampling_unit = "task_id"`) — zero charge change, strictly PDB-only.
   - `data/cry2_24_tasks.csv` (24 rows = 8 CRY2 star-map edges around `SHP656` on `cry2_7v8z`/`cry2_7ej9` × 3 reps, `resampling_unit = "task_id"`) — zero charge change, strictly PDB-only.
   - `data/planted_hrex_bad_8.csv` (8 rows, `resampling_unit = "fixture_id"`) — defective HREX/SPO specs refused fail-closed.
   - `data/clean_hrex_fixtures_8.csv` (8 rows, `resampling_unit = "fixture_id"`) — clean HREX/SPO specs accepted.
   - `data/cycle_closure_ka_8.csv` (8 rows, `resampling_unit = "cycle_id"`) — exact synthetic 3-edge cycle closure.
   - `data/frame_offset_ka_8.csv` (8 rows, `resampling_unit = "frame_id"`) — exact `+2.50 angstrom` bound/free rigid frame offset recovery.
3. **Method & estimator choices:** `claimcheck.relate` `binomial_count` for pass/reject staging and fixture checks (`[0.9, 1.0]`, `[0.5, 1.0]`, `[0.0, 0.5]`), `mean` for Guard-8 GPU-hour reconciliation (`4.0` GPU-h/task at 2.5 ns/win, `8.0` GPU-h/task at 5.0 ns/win), `mean` for `CYCLE_CLOSURE_KNOWN_ANSWER` (`claimed = 0.0 kcal/mol`), `FRAME_OFFSET_KNOWN_ANSWER` (`claimed = 2.50 angstrom`), and `RANDOM_GAUSSIAN_NULL_CONTROL` (`[-0.75, 0.75]`). Post-GPU `context.pending.toml` pre-registers `mae_difference`, `mean`, `binomial_count`, `pool_check`, and `pooled_se` under family `spo_hrex_f3`.
4. **Named controls:** `PLANTED_BAD_REFUSED_CONTROL` (8 defective specs), `CLEAN_FIXTURES_PASS_KNOWN_ANSWER` (8 clean specs), `CYCLE_CLOSURE_KNOWN_ANSWER` (`0.0 kcal/mol`), `FRAME_OFFSET_KNOWN_ANSWER` (`2.50 angstrom`), and `RANDOM_GAUSSIAN_NULL_CONTROL` (seeded `gauss(0, 1)` across 39 Hsp90 tasks).
5. **Units & sign conventions:** UDUNITS-2 units: `kcal/mol` (energies/ΔΔG/cycle closure), `angstrom` (distances/frame offset), `s` (wall-clock seconds), `h` (GPU-hours per task; exact `wall_seconds * gres_gpu / 3600`), `e` (formal net charge change), `1` (dimensionless pass/fail flags, window counts, swap acceptance rates, Gaussian null). For post-GPU `mae_difference`, negative values indicate lower error than static `gcmc_seeded` / `unseeded_dry`.
6. **Expected cost:** CPU staging and verification `< 60 s` locally. Planned RTX 4090 compute budget (empirical `j0`/`j1` `fep_ab` on/off ratio `9,855 / 4,218 s = 2.34x`, baseline `4.00 GPU-h/task` at `2.5 ns/win`, `8.00 GPU-h/task` at `5.0 ns/win`): Stage 3A Hsp90 `3RLP` = `156.0 GPU-h` at 2.5 ns/win (`312.0 GPU-h` at 5.0 ns/win); Stage 3B CRY1 + CRY2 = `192.0 GPU-h` at 2.5 ns/win (`384.0 GPU-h` at 5.0 ns/win); combined `348.0 GPU-h` at 2.5 ns/win (`696.0 GPU-h` at 5.0 ns/win). Note: ring-breaking edges (`cmpd_9 -> cmpd_7`, `cmpd_9 -> cmpd_8`) schedule `22` initial windows and may require extra wall-clock headroom above the uniform `4.00 GPU-h/task` baseline.

## Subagent Decomposition & Disjoint Boundaries

Every subagent logged in `research/subagents.jsonl` declares all four brief fields (`objective`, `output_format`, `tools_and_sources`, `task_boundaries`) and owns strictly disjoint paths inside Wave 1.

| id | wave | effort_tier | objective | output_format | tools_and_sources | owned_paths | excluded_paths | max_tool_calls |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `sa_csbrt_hook` | 1 | `complex` | Specify masked active-wall SPO-GCMC + OpenFE 1.10.0 HREX hook contract (12 items) | `scripts/spec_hrex_spo_hook.py` + `data/hook_contract_12.csv` | Read-only `csbrt/src/csbrt/{prepare_fep.py,run_fep_leg.py,gci_rex.py,openfe_settings.yaml}` | `scripts/spec_hrex_spo_hook.py`, `data/hook_contract_12.csv` | All other 4 subagents' paths + orchestrator files | 20 |
| `sa_hsp90_13edge` | 1 | `complex` | Stage 13 real Hsp90 `3RLP` edges × 3 reps = 39 tasks with `W903` and ring-breaking flags | `scripts/stage_hsp90_39.py` + `data/hsp90_39_tasks.csv` | Read-only `full_195_tasks.tsv`, `hsp90_3rlp_openfe/data/edges.csv`, zip `hsp90_water_hbond_contacts.csv`, `openfe_stage2_legs.csv` | `scripts/stage_hsp90_39.py`, `data/hsp90_39_tasks.csv` | All other 4 subagents' paths + orchestrator files | 20 |
| `sa_cry1_8edge` | 1 | `complex` | Stage 8 neutral PDB-only CRY1 star-map edges (`KL001`, `cry1_7dli`) × 3 reps = 24 tasks | `scripts/stage_cry1_24.py` + `data/cry1_24_tasks.csv` | Read-only zip `pdb_dual_isoform_minimax_pareto_shortlist.csv`, `pdb_cry1_three_top10_lists.csv`, `stage3_water_scored_candidates.csv`, `staged_cohort_12.csv` | `scripts/stage_cry1_24.py`, `data/cry1_24_tasks.csv` | All other 4 subagents' paths + orchestrator files | 20 |
| `sa_cry2_8edge` | 1 | `complex` | Stage 8 neutral PDB-only CRY2 star-map edges (`SHP656`, `cry2_7v8z`/`cry2_7ej9`) × 3 reps = 24 tasks | `scripts/stage_cry2_24.py` + `data/cry2_24_tasks.csv` | Read-only zip `pdb_dual_isoform_minimax_pareto_shortlist.csv`, `pdb_cry2_three_top10_lists.csv`, `stage3_water_scored_candidates.csv`, `staged_cohort_12.csv` | `scripts/stage_cry2_24.py`, `data/cry2_24_tasks.csv` | All other 4 subagents' paths + orchestrator files | 20 |
| `sa_controls` | 1 | `complex` | Build fail-closed validator, 8 bad + 8 clean fixtures, cycle-closure & frame-offset known answers | `scripts/stage_controls.py` + 4 CSVs under `data/` | Synthetic exact checks + read-only `csbrt/` constraints | `scripts/stage_controls.py`, `data/planted_hrex_bad_8.csv`, `data/clean_hrex_fixtures_8.csv`, `data/cycle_closure_ka_8.csv`, `data/frame_offset_ka_8.csv` | All other 4 subagents' paths + orchestrator files | 20 |

## Phase Summaries & Checkpoints

- **Wave 0 (Init):** Project initialized with `[research]` schema and external memory; primary sources inspected read-only (Hsp90 `3RLP` 13 edges, `W903` clash on `cmpd_13 -> cmpd_17`, Stage-2 `BP4` `89/385` legs `>= 0.30`, PDB-only CRY1/CRY2 neutral charge audit rejecting `+1`/`-1`/`+2` candidates from the zero-charge-change star map).
- **Wave 1 (Complete):** Executed 5 strictly disjoint parallel `self` subagents (`sa_csbrt_hook`, `sa_hsp90_13edge`, `sa_cry1_8edge`, `sa_cry2_8edge`, `sa_controls`) producing 5 standalone scripts and 8 zero-empty/zero-NaN CSVs under `scripts/` and `data/`; logged all 5 records in `research/subagents.jsonl` via `claimcheck_log_subagent`. Upgraded `cycle_closure_ka_8.csv` (`%.4f` CSV round-trip) and `frame_offset_ka_8.csv` (80-col PDB `%8.3f` round-trip) to test real file-serialization precision with nonzero rounding variance.
- **Wave 2 (Complete):** Wired portable `Snakefile`, authored `context.toml` (20 pre-GPU claims, `0` spec errors, `0` warnings, `interleaved_spo_hrex --supersedes--> static_s0_seeded_hrex`, 2 `untested` prospective claims), `context.pending.toml` (`family = "spo_hrex_f3"`), `cluster/LAUNCH_4090.md`, `README.md`, and `tests/test_openfe_interleaved_spo_rbfe.py`; executed `snakemake -n && snakemake -c1`; answered both open `Q_BELIEF_*` questions in `results/proposals.json`; all 5 gates exited 0 (`16/16` quotable, `12/12` `multi_agent_research`).

## Citation & End-State Verification Checklist

- [x] Every `[[relationships]]` block has `[relationships.evidence]` with `source`, `locator`, and `extracted_by` pointing at a primary source or exact rule/file.
- [x] Every `manual` dataset records `source`, `retrieved`, and `sha256` (all 8 staged CSVs are `origin = "computed"` via Snakemake rules).
- [x] Both `_CONTROL` and `_KNOWN_ANSWER` claims are registered (`PLANTED_BAD_REFUSED_CONTROL`, `RANDOM_GAUSSIAN_NULL_CONTROL`, `CLEAN_FIXTURES_PASS_KNOWN_ANSWER`, `CYCLE_CLOSURE_KNOWN_ANSWER`, `FRAME_OFFSET_KNOWN_ANSWER`).
- [x] `python3 -m claimcheck.validate . --check` exits 0.
- [x] `snakemake -n && snakemake -c1` completes with `.snakemake/metadata` checkpoints (`16/16` quotable).
- [x] `python3 -m claimcheck.scrutiny . --check` exits 0 with `0` warnings over `20` claims.
- [x] `python3 -m claimcheck.grading .` exits 0 (`16/16` quotable).
- [x] `python3 /home/antigravity/BenCree/claimcheck/check_bestpractices.py --paper multi_agent_research --root .` passes 12/12.
- [x] `pytest -q tests` exits 0 (`6/6` passed).
