# Research Plan: cry1_cry2_prospective_panel_27p5ns_md

> Schema: `anthropic-multi-agent-research-v1` · Source: https://www.anthropic.com/research/multi-agent-research-system
> Persist the plan here before spawning subagents so context truncation (>200k tokens)
> never loses the strategy, boundaries, or pre-registered hypotheses.

## Research Question & Effort Tier

- **Question:** Stage, verify, and pre-register Experiment `F1` — an explicit-water `5.0 ns` pre-gate (`k = 4` packed) followed by `27.5 ns` coupled SPO-GCMC+MD (`k = 2` packed to unpacked) across 16 strictly PDB-only complexes (`8` CRY1 + `8` CRY2, clearing Guard 6 `N >= 8` per isoform) × `3` independent SPO seeds (`48` tasks) — without fabricating any MD trajectory outputs. Post-GPU execution tests whether dual-isoform minimax-Pareto leads and mechanism probes retain pose (`<= 2.5` Å) and `WA1`/`WA2` occupancy (`>= 0.75`) and whether SPO-hydrated runs outperform dry-emptied controls.
- **Effort tier:** `complex` (`5` disjoint Wave-1 subagents, `wave_size = 5`, `max_tool_calls = 20` per subagent).
- **Token economics:** Decomposing the 48-task panel and control suite across 5 disjoint filesystem-backed workers (CRY1 Pareto, CRY2 Pareto, CRY1 probes, CRY2 probes, and validation controls) isolates provenance checks per primary CSV and prevents cross-isoform conflation.

## Pre-Registered Lab-Book Plan

1. **Question & decision rule:** Staging passes iff all 48 tasks map to strictly RCSB PDB structures (`cry1_7dli`, `cry2_7ej9`, `cry2_7v8z`), assign 48 collision-free RNG seeds, enforce `packing_fraction <= 0.85` on all 14 ITBM candidates (with native crystal `SHP656 = 0.9593` explicitly exempt), reconcile Guard-8 GPU-hours (`20.16` + `117.60–162.24 GPU-h`), refuse all 8 planted-bad fixtures (`0/8` falsely accepted), accept all 8 clean fixtures (`8/8`), recover a rigid `+2.50` Å mean translation offset, and keep standard-normal noise within `[-0.75, 0.75]`. Post-GPU criteria are pre-registered in `context.pending.toml`.
2. **Files, rows & independent unit (`resampling_unit`):**
   - `data/pareto_cry1_12.csv` (12 rows; `resampling_unit = "task_id"`): `ITBM_13188`, `ITBM_12395`, `ITBM_04960`, `KL001` in `cry1_7dli` × 3 seeds.
   - `data/pareto_cry2_12.csv` (12 rows; `resampling_unit = "task_id"`): `ITBM_13188` (`cry2_7ej9`), `ITBM_12395` (`cry2_7v8z`), `ITBM_04960` (`cry2_7v8z`), `SHP656` (`cry2_7v8z`) × 3 seeds.
   - `data/probes_cry1_12.csv` (12 rows; `resampling_unit = "task_id"`): `ITBM_05169`, `ITBM_07761`, `ITBM_31109`, `ITBM_12774` in `cry1_7dli` × 3 seeds.
   - `data/probes_cry2_12.csv` (12 rows; `resampling_unit = "task_id"`): `ITBM_12687`, `ITBM_06939`, `ITBM_33046`, `ITBM_09932` in `cry2_7v8z` × 3 seeds.
   - `data/planted_bad_8.csv` (8 rows; `resampling_unit = "fixture_id"`), `data/clean_fixtures_8.csv` (8 rows; `resampling_unit = "fixture_id"`), `data/rmsd_offset_ka_8.csv` (8 rows; `resampling_unit = "case_id"`).
3. **Method & estimator choices:** `binomial_count` (exact two-sided 95% Clopper-Pearson) for 0/1 staging and fixture gates (`claimed_range = [0.70, 1.0]` at `N = 12` because the exact 95% Clopper-Pearson lower bound at `12/12` is `0.7354`, below `0.75`; `[0.0, 0.5]` at `0/8`; `[0.5, 1.0]` at `8/8`), `mean` for `RMSD_OFFSET_KNOWN_ANSWER` (`claimed = 2.50` across symmetric offsets `2.15..2.85` Å so bootstrap CI is non-degenerate) and `RANDOM_GAUSSIAN_NULL_CONTROL` (`[-0.75, 0.75]`). Post-GPU paired comparisons pre-register `sign_flip_mean` under `family = "f1_panel_27p5ns"`.
4. **Named controls:** `PLANTED_BAD_REFUSED_CONTROL` (negative control, 8 defective fixtures including duplicate seed, quarantined `cry1_an139_phr` and `cry1_h08`, excluded host `g0`, wrong packing `k=3`, missing `t0`, nonzero `k_CA`, and ITBM packing `0.92`), `RANDOM_GAUSSIAN_NULL_CONTROL` (seeded `gauss(0, 1)` draw), `CLEAN_FIXTURES_PASS_KNOWN_ANSWER` (positive known answer, 8 valid fixtures), and `RMSD_OFFSET_KNOWN_ANSWER` (rigid `+2.50` Å translation offset recovery).
5. **Units & sign conventions:** Indicators and packing fractions use `1`; identifiers use `identifier`; projected GPU times use `h`; rigid RMSD offsets use `angstrom`; post-GPU paired `dry_minus_spo_rmsd_A` uses positive = hydrated better, `spo_minus_dry_prolif_tanimoto` uses positive = hydrated better.
6. **Expected cost:** Local staging and verification run on CPU in `< 1 min`. Projected RTX 4090 compute budget (not yet executed): `20.16 GPU-h` for the `5.0 ns` `k=4` packed pre-gate (`~20.2 h` on 1× 4090, `~5.0 h` on 4× 4090) plus `117.60–162.24 GPU-h` for `27.5 ns` coupled SPO-GCMC+MD (`k=2` packed to unpacked; `4.9–6.8 d` on 1× 4090, `1.2–1.7 d` on 4× 4090). Combined: `137.76–182.40 GPU-h`.

## Subagent Decomposition & Disjoint Boundaries

Every subagent logged in `research/subagents.jsonl` declares all four brief fields (`objective`, `output_format`, `tools_and_sources`, `task_boundaries`) and owns strictly disjoint paths inside parallel `wave = 1`.

| id | wave | effort_tier | objective | output_format | tools_and_sources | owned_paths | excluded_paths | max_tool_calls |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `sa_pareto_cry1` | 1 | `complex` | Stage 12 CRY1 minimax-Pareto + KL001 tasks from zip CSVs | Python script + 12-row CSV | `zipfile`, `csv`, primary zip archive | `scripts/stage_pareto_cry1.py`, `data/pareto_cry1_12.csv` | other 4 agents' scripts/CSVs | 20 |
| `sa_pareto_cry2` | 1 | `complex` | Stage 12 CRY2 minimax-Pareto + SHP656 tasks from zip CSVs | Python script + 12-row CSV | `zipfile`, `csv`, primary zip archive | `scripts/stage_pareto_cry2.py`, `data/pareto_cry2_12.csv` | other 4 agents' scripts/CSVs | 20 |
| `sa_probes_cry1` | 1 | `complex` | Stage 12 CRY1 mechanism & top3 assay probe tasks from zip CSVs | Python script + 12-row CSV | `zipfile`, `csv`, primary zip archive | `scripts/stage_probes_cry1.py`, `data/probes_cry1_12.csv` | other 4 agents' scripts/CSVs | 20 |
| `sa_probes_cry2` | 1 | `complex` | Stage 12 CRY2 mechanism & top3 assay probe tasks from zip CSVs | Python script + 12-row CSV | `zipfile`, `csv`, primary zip archive | `scripts/stage_probes_cry2.py`, `data/probes_cry2_12.csv` | other 4 agents' scripts/CSVs | 20 |
| `sa_controls` | 1 | `complex` | Generate 8+8 validator fixtures and +2.50 angstrom rigid-offset KA | Python script + three 8-row CSVs | Python stdlib `csv`, `math` | `scripts/stage_controls.py`, `data/planted_bad_8.csv`, `data/clean_fixtures_8.csv`, `data/rmsd_offset_ka_8.csv` | other 4 agents' scripts/CSVs | 20 |

## Phase Summaries & Checkpoints

- **Wave 0 (Init):** Project initialised with `[research]` schema, `AGENTS.md`, `Snakefile`, and external memory.
- **Wave 1 (Staging & Controls):** Five disjoint staging scripts read primary metadata from `deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` and generate 7 verified CSVs (`48` tasks spanning `8` CRY1 + `8` CRY2 complexes across `cry1_7dli`, `cry2_7ej9`, `cry2_7v8z` plus `8+8` validator fixtures and `8` rigid-translation KA cases). Zero MD trajectories were run or fabricated.
- **Wave 2 (Adjudication & Escalation):** Portable `Snakefile` executes staging scripts and shared `claimcheck.workflow.RULES`, producing `results/claims.json`, `results/belief.json`, `results/croissant.json`, `results/graph.ttl`, and `results/dcat.ttl`. Open `Q_*` questions for the two `untested` prospective hypotheses are answered in `results/proposals.json` with exact RTX 4090 cost estimates.

## Citation & End-State Verification Checklist

- [x] Every `[[relationships]]` block has `[relationships.evidence]` with `source`, `locator`, and `extracted_by` pointing at a primary source or exact rule/file.
- [x] Zero `manual` datasets required (all 7 CSVs are `computed` from read-only zip/synthetic scripts via `Snakefile`).
- [x] Both `_CONTROL` (`PLANTED_BAD_REFUSED_CONTROL`, `RANDOM_GAUSSIAN_NULL_CONTROL`) and `_KNOWN_ANSWER` (`RMSD_OFFSET_KNOWN_ANSWER`, `CLEAN_FIXTURES_PASS_KNOWN_ANSWER`) claims are registered.
- [x] `python3 -m claimcheck.validate . --check` exits 0.
- [x] `snakemake -n && snakemake -c1` completes with `.snakemake/metadata` checkpoints.
- [x] `python3 -m claimcheck.scrutiny . --check` reports 0 warnings.
- [x] `python3 -m claimcheck.grading .` verifies quotable outputs and `results/graph.ttl`.
- [x] `python3 /home/antigravity/BenCree/claimcheck/check_bestpractices.py --paper multi_agent_research --root . --severity must` passes 12/12.
