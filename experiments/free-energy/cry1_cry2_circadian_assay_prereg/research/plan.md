# Research Plan: cry1_cry2_circadian_assay_prereg

> Schema: `anthropic-multi-agent-research-v1` · Source: https://www.anthropic.com/research/multi-agent-research-system
> Persist the plan here before spawning subagents so context truncation (>200k tokens)
> never loses the strategy, boundaries, or pre-registered hypotheses.

## Research Question & Effort Tier

- **Question:** Can we stage a blinded, RCSB-PDB-only, control-paired 16-slot circadian wet-lab assay pre-registration panel (`F6a`: 8 CRY1 + 8 CRY2 covering the 12 nominated ITbM leads, `KL001`/`SHP656` positive controls, and 2 top-ranked extras) with zero quarantined non-PDB structures, zero fabricated wet-lab outcomes, and validated negative/known-answer/displacement/null controls?
- **Effort tier:** `comparison` (2 strictly disjoint writer subagents in `wave = 1`: panel staging vs independent fault/twin/null controls).
- **Token economics:** single-agent loops typically use ~4× chat tokens and multi-agent systems ~15× chat tokens; isolating panel staging from fault-injection and control verification enforces independence and prevents circular checks while keeping total subagent count at 2 (within `[2, 4]`).

## Pre-Registered Lab-Book Plan

Complete these six lines before running experiments or viewing answers:

1. **Question & decision rule:** Pre-registration passes when all 16 unique compound-isoform slots (8 CRY1 + 8 CRY2) satisfy `slot_complete_ok = 1`, all 8 planted corrupt rows return `falsely_accepted = 0`, all 8 clean twin rows return `accepted_ok = 1`, the non-zero coordinate-displacement ruler recovers mean `2.50` angstrom across 8 non-degenerate offsets (`2.00` to `3.00` angstrom), and the seeded standard-normal null stays inside `[-0.75, 0.75]`. Post-wet-lab hypotheses (`Per2-dLuc`, `CRY1-FLAG3`, DSF/SPR, X-ray co-crystal) are frozen in `context.pending.toml` (`family = "wetlab_panel"`).
2. **Files, rows & independent unit (`resampling_unit`):**
   - `data/assay_panel_16.csv` — 16 rows (8 CRY1 in `cry1_7dli` + 8 CRY2 in `cry2_7v8z`), independent unit `assay_slot_id`.
   - `data/planted_bad_8.csv` — 8 planted single-fault corrupt rows, independent unit `fixture_id`.
   - `data/clean_fixtures_8.csv` — 8 paired clean twin rows with distinct 3D offsets centered at `2.50` angstrom, independent unit `fixture_id`.
   - `data/random_null_24.csv` — 24 seeded `random.Random(20261227).gauss(0, 1)` rows, independent unit `null_id`.
3. **Method & estimator choices:** `claimcheck.relate` `binomial_count` (`p_null = 0.5`) for binary staging/control counts and `mean` for template crystallographic resolution, non-zero displacement recovery, and the Gaussian null baseline.
4. **Named controls:** `PLANTED_BAD_REFUSED_CONTROL` (8 corrupt rows refused), `CLEAN_FIXTURES_PASS_KNOWN_ANSWER` (8 clean twins accepted), `COORDINATE_OFFSET_KNOWN_ANSWER` (non-zero `2.50` angstrom mean displacement without superposition), and `RANDOM_GAUSSIAN_NULL_CONTROL` (seeded N(0, 1) over 24 rows).
5. **Units & sign conventions:** `1` (dimensionless counts, indicators, packing fraction, Gaussian null), `0.1 nm` (angstrom for `structure_resolution_A`, `planted_offset_A`, `recovered_offset_A`); `slot_complete_ok = 1` means pass, `falsely_accepted = 1` means defect slipped through.
6. **Expected cost:** `0.00 GPU-h` (CPU-only Python staging + Snakemake adjudication, < 30 s wall time; tool-call budget 12 per subagent).

## Subagent Decomposition & Disjoint Boundaries

Every subagent logged in `research/subagents.jsonl` must declare all four brief fields (`objective`, `output_format`, `tools_and_sources`, `task_boundaries`) and own strictly disjoint paths inside any parallel wave.

| id | wave | effort_tier | objective | output_format | tools_and_sources | owned_paths | excluded_paths | max_tool_calls |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `sa_assay_panel` | 1 | `comparison` | Stage the 16-slot CRY1/CRY2 assay pre-registration CSV from read-only deliverable CSVs and expose shared validator + Euclidean distance helpers. | CSV (`data/assay_panel_16.csv`) + Python module (`scripts/stage_assay_panel.py`) | Read-only zip archive `deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` (`pdb_dual_isoform_minimax_pareto_shortlist.csv`, `pdb_cry1_three_top10_lists.csv`, `pdb_cry2_three_top10_lists.csv`, `dual_isoform_champions_3.csv`, `staged_cohort_12.csv`, `pdb_only_structures_18.csv`, `quarantined_non_pdb_6.csv`) | `data/assay_panel_16.csv`, `scripts/stage_assay_panel.py` | `data/planted_bad_8.csv`, `data/clean_fixtures_8.csv`, `data/random_null_24.csv`, `scripts/stage_controls.py` | 12 |
| `sa_assay_controls` | 1 | `comparison` | Build 8 planted single-fault negative-control rows, 8 paired clean twin rows with non-zero anchor displacements, and 24 seeded Gaussian null rows reusing `validate_assay_row`. | CSVs (`data/planted_bad_8.csv`, `data/clean_fixtures_8.csv`, `data/random_null_24.csv`) + Python script (`scripts/stage_controls.py`) | `scripts/stage_assay_panel.py` validator/distance helpers; read-only zip `quarantined_non_pdb_6.csv` and `pdb_only_structures_18.csv` | `data/planted_bad_8.csv`, `data/clean_fixtures_8.csv`, `data/random_null_24.csv`, `scripts/stage_controls.py` | `data/assay_panel_16.csv`, `scripts/stage_assay_panel.py` | 12 |

## Phase Summaries & Checkpoints

Summarize each completed wave here before launching the next wave or handing off to a fresh subagent context. Durable execution checkpoints live in Snakemake's `.snakemake/metadata/` store.

- **Wave 0 (Init):** Project initialised with `[research]` schema and external memory; primary CSVs verified inside `deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip`.
- **Wave 1 (Staging & Controls):** `sa_assay_panel` and `sa_assay_controls` wrote strictly disjoint staging scripts and CSV artifacts via Snakemake (`stage_assay_panel`, `stage_controls`); `context.toml` and `context.pending.toml` freeze staging checks and prospective wet-lab hypotheses.
- **Wave 2 (Adjudication & Escalation):** Executed `snakemake -n && snakemake -c1`, extracted open `Q_*` questions via `claimcheck.propose`, answered every open prospective question, and verified all 5 gates.

## Citation & End-State Verification Checklist

- [x] Every `[[relationships]]` block has `[relationships.evidence]` with `source`, `locator`, and `extracted_by` pointing at a primary source or exact rule/file.
- [x] Zero `manual` datasets active in `context.toml` (all active staging datasets are `origin = "computed"` via Snakemake; pending wet-lab `manual` datasets stay in `context.pending.toml`).
- [x] `_CONTROL`, `_KNOWN_ANSWER` (including non-zero displacement ruler), and seeded Gaussian null control claims are registered.
- [x] `python3 -m claimcheck.validate . --check` exits 0.
- [x] `snakemake -n && snakemake -c1` completes with `.snakemake/metadata` checkpoints.
- [x] `python3 -m claimcheck.scrutiny . --check` exits 0 with zero defect warnings.
- [x] `python3 -m claimcheck.grading .` exits 0.
- [x] `python3 /home/antigravity/BenCree/claimcheck/check_bestpractices.py --paper multi_agent_research --root .` reports 12/12 PASS.
- [x] `python3 -m pytest -q tests` exits 0.
