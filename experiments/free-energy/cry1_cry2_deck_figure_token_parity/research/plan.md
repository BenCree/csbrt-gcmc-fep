# Research Plan: cry1_cry2_deck_figure_token_parity

> Schema: `anthropic-multi-agent-research-v1` · Source: https://www.anthropic.com/research/multi-agent-research-system
> Persist the plan here before spawning subagents so context truncation (>200k tokens)
> never loses the strategy, boundaries, or pre-registered hypotheses.

## Research Question & Effort Tier

- **Question:** Across all 21 content slides (`s02` through `s22`) of `cry1_cry2_water_lead_deck`, does `scripts/build_slide_figures.py` remain numerically, structurally, and textually consistent with `results/tokens.tsv` and `config/slides_blueprint_16.toml`? Either outcome answers deck readiness: passing confirms external-talk parity, while refuting pinpoints exact lines requiring remediation before rebuilding v2.
- **Effort tier:** `comparison`
- **Token economics:** Three disjoint wave-1 workers partition the audit cleanly into first-half slides (`s02` to `s11`), second-half slides (`s12` to `s22`), and the shared AST/regex detector plus 8+8 control fixtures, avoiding context overlap while sharing one detector code path.

## Pre-Registered Lab-Book Plan

1. **Question & decision rule:** Pre-register `DECK_FIGURES_PARITY_PASS` requiring at least 0.95 parity across 21 slides; any hard contradiction between `build_slide_figures.py`, `tokens.tsv`, `slides_blueprint_16.toml`, or plotted arm-B occupancy CSVs sets `parity_ok = 0` and triggers honest refutation plus remediation proposals.
2. **Files, rows & independent unit (`resampling_unit`):**
   - `data/audit_s02_s11.csv` (10 rows, `slide_id` `s02` to `s11`)
   - `data/audit_s12_s22.csv` (11 rows, `slide_id` `s12` to `s22`)
   - `data/audit_all_21.csv` (21 rows, `slide_id` `s02` to `s22`, plus seeded `gaussian_null`)
   - `data/planted_fig_drift_8.csv` (8 rows, `fixture_id`)
   - `data/clean_fig_fixtures_8.csv` (8 rows, `fixture_id`)
3. **Method & estimator choices:** `binomial_count` (exact Clopper-Pearson interval) for `DECK_TOKENS_PRESENT_OK`, `DECK_FIGURES_PARITY_PASS`, `PLANTED_BAD_REFUSED_CONTROL`, and `CLEAN_FIXTURES_PASS_KNOWN_ANSWER`; `mean` (cluster bootstrap) for `RANDOM_GAUSSIAN_NULL_CONTROL`.
4. **Named controls:** `PLANTED_BAD_REFUSED_CONTROL` (8 planted defective figure snippets, `falsely_accepted = 0` expected in `[0.0, 0.5]`), `CLEAN_FIXTURES_PASS_KNOWN_ANSWER` (8 clean token-bound snippets, `accepted_ok = 1` expected in `[0.5, 1.0]`), and `RANDOM_GAUSSIAN_NULL_CONTROL` (seeded standard normal draw over 21 slides in `[-0.75, 0.75]`).
5. **Units & sign conventions:** `boolean` (`1` = pass/present/falsely accepted, `0` = otherwise), `count` (integer counts), `line` (1-based line number), `identifier` (slide or fixture key), `1` (dimensionless Gaussian null). Higher `parity_ok` means fewer figure-token discrepancies.
6. **Expected cost:** 0.00 GPU-h (~10 s CPU wall time locally; 7 to 8 tool calls per worker, cap 14).

## Subagent Decomposition & Disjoint Boundaries

Every subagent logged in `research/subagents.jsonl` declares all four brief fields (`objective`, `output_format`, `tools_and_sources`, `task_boundaries`) and owns strictly disjoint paths inside wave 1.

| id | wave | effort_tier | objective | output_format | tools_and_sources | owned_paths | excluded_paths | max_tool_calls |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `sa_audit_s02_s11` | 1 | `comparison` | Audit slides `s02` to `s11` against `tokens.tsv`, `slides_blueprint_16.toml`, and `build_slide_figures.py` | CSV `data/audit_s02_s11.csv` + script | AST/regex detector + read-only deck sources | `scripts/audit_s02_s11.py`, `data/audit_s02_s11.csv` | `scripts/audit_s12_s22.py`, `data/audit_s12_s22.csv`, `scripts/check_fig_tokens.py`, `data/planted_fig_drift_8.csv`, `data/clean_fig_fixtures_8.csv` | 14 |
| `sa_audit_s12_s22` | 1 | `comparison` | Audit slides `s12` to `s22` against `tokens.tsv`, `slides_blueprint_16.toml`, `build_slide_figures.py`, and `arm_b_per_ligand_paired.csv` | CSV `data/audit_s12_s22.csv` + script | AST/regex detector + read-only deck sources | `scripts/audit_s12_s22.py`, `data/audit_s12_s22.csv` | `scripts/audit_s02_s11.py`, `data/audit_s02_s11.csv`, `scripts/check_fig_tokens.py`, `data/planted_fig_drift_8.csv`, `data/clean_fig_fixtures_8.csv` | 14 |
| `sa_fig_tokens` | 1 | `comparison` | Build shared AST/regex detector and evaluate 8 planted defective plus 8 clean fixtures | CSVs `data/planted_fig_drift_8.csv`, `data/clean_fig_fixtures_8.csv` + script | Python `ast`, `re`, `csv` | `scripts/check_fig_tokens.py`, `data/planted_fig_drift_8.csv`, `data/clean_fig_fixtures_8.csv` | `scripts/audit_s02_s11.py`, `data/audit_s02_s11.csv`, `scripts/audit_s12_s22.py`, `data/audit_s12_s22.csv` | 14 |

## Phase Summaries & Checkpoints

- **Wave 0 (Init):** Experiment initialized with `[research]` schema and external memory; read-only primary deck sources inspected.
- **Wave 1 (Parallel audit + detector controls):** Shared detector `scripts/check_fig_tokens.py` caught 8/8 planted defects and accepted 8/8 clean fixtures. `sa_audit_s02_s11` flagged real defects on `s04`, `s05`, `s06`, `s08`, and `s10` (5/10 clean, plus cross-slide note on `s09`). `sa_audit_s12_s22` flagged real defects on `s18`, `s20`, and `s22` (8/11 clean).
- **Wave 2 (Adjudication, belief propagation & remediation):** Snakemake executed full DAG into `results/claims.json`, `results/belief.json`, `results/croissant.json`, `results/graph.ttl`, and `results/dcat.ttl`. Refutation of `DECK_FIGURES_PARITY_PASS` marks `figure_script_parity` as `falsified` in `results/belief.json` and drives answered remediation questions in `results/proposals.json`.

## Citation & End-State Verification Checklist

- [x] Every `[[relationships]]` block has `[relationships.evidence]` with `source`, `locator`, and `extracted_by`.
- [x] All datasets use `origin = "computed"` with zero empty or NaN cells.
- [x] Both `_CONTROL` and `_KNOWN_ANSWER` claims are registered and verified.
- [x] `python3 -m claimcheck.validate . --check` exits 0.
- [x] `snakemake -n && snakemake -c1` completes with `.snakemake/metadata` checkpoints.
- [x] `python3 -m claimcheck.scrutiny . --check` exits 0 with zero defect warnings.
- [x] `python3 -m claimcheck.grading .` verifies all outputs as `EXECUTED`.
- [x] `python3 /home/antigravity/BenCree/claimcheck/check_bestpractices.py --paper multi_agent_research --root .` exits 0 (12/12 PASS).
- [x] `pytest -q tests` exits 0.
