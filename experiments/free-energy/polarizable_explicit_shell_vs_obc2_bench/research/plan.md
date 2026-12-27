# Research Plan: polarizable_explicit_shell_vs_obc2_bench

> Schema: `anthropic-multi-agent-research-v1` · Source: https://www.anthropic.com/research/multi-agent-research-system
> Experiment ID: `F5` (pre-GPU staging, strict-PDB filtering, Guard-8 RTX 4090 budget reconciliation, and two-sided controls).

## Research Question & Effort Tier

- **Question:** Are all 94 complexes (`76` `water_set` complexes across 8 targets plus `18` strictly deposited RCSB PDB CRY1/CRY2 entries excluding all 6 quarantined non-PDB structures) deterministically staged for 20-frame SPO-GCMC explicit `6.0 angstrom` hydration-shell `MACE-POLAR-1M` and `UMA` cluster subtraction (replacing single-frame continuum `OBC2`), with Guard-8 RTX 4090 GPU-hour budgets reconciled to `16.40 GPU-h` and verified two-sided controls prior to GPU launch?
- **Effort tier:** `comparison` (3 disjoint parallel subagents in wave 1 covering `water_set`, `CRY1/CRY2`, and controls/known-answers).
- **Token economics:** Decomposing staging across 3 independent filesystem-owned subagents prevents cross-contamination between the `water_set` cohort, the strict-PDB CRY1/CRY2 filter, and the adversarial/known-answer validator while staying inside the `comparison` budget (`2-4` subagents, `<= 15` tool calls each).

## Pre-Registered Lab-Book Plan

1. **Question & decision rule:** Pre-GPU staging passes if all 76 `water_set` complexes and 18 deposited CRY1/CRY2 PDB entries pass staging invariants, Guard-8 reconciles to `< 1e-6 h` per complex, all 8 planted bad fixtures are rejected, all 8 clean fixtures are accepted, rigid `+2.50 angstrom` PDB round-trip offset recovers `2.50 angstrom`, and seeded Gaussian noise mean lies inside `[-0.75, 0.75]`. Post-GPU scientific superiority over single-frame `OBC2` is pre-registered separately in `context.pending.toml` (`family = "explicit_shell_f5"`).
2. **Files, rows & independent unit (`resampling_unit`):**
   - `data/waterset_76_shells.csv` (`76` rows, `resampling_unit = "complex_id"`).
   - `data/cry_18_shells.csv` (`18` rows, `resampling_unit = "structure_id"`).
   - `data/planted_shell_defects_8.csv` (`8` rows, `resampling_unit = "fixture_id"`).
   - `data/clean_shell_fixtures_8.csv` (`8` rows, `resampling_unit = "fixture_id"`).
   - `data/offset_ka_8.csv` (`8` rows, `resampling_unit = "check_id"`).
3. **Method & estimator choices:** `claimcheck.relate` `binomial_count` (exact Clopper-Pearson intervals, zero resampled bias) for staging/control pass rates and `mean` (bootstrap over independent units) for `SHELL_OFFSET_KNOWN_ANSWER` and `RANDOM_GAUSSIAN_NULL_CONTROL`. Post-GPU claims use `spearman_difference`, `mae_difference`, and `mean` on `delta3`.
4. **Named controls:** `PLANTED_BAD_REFUSED_CONTROL` (8 defective fixtures including missing PBC, OBC2 leak, quarantined `AN139`/`H08`, `500 angstrom` half-cell drift, negative seed, `4.0 angstrom` radius, and omitted Guard-8 `k_packed`), `RANDOM_GAUSSIAN_NULL_CONTROL` (seeded `N(0, 1)` over 76 complexes), `CLEAN_FIXTURES_PASS_KNOWN_ANSWER` (8 valid fixtures including `k_packed = 2` and `4`), and `SHELL_OFFSET_KNOWN_ANSWER` (rigid `+2.50 angstrom` PDB fixed-column round-trip).
5. **Units & sign conventions:** Distances/radii/offsets/RMSDs in `angstrom`; wall times in `s`; GPU budgets in `h`; box density in `g/cm3`; counts, seeds, binary flags, and Gaussian null in `1`. Higher binary indicators mean pass except `falsely_accepted` (`0` = refused defect).
6. **Expected cost:** CPU staging runs in `< 10 s` (`0.00 GPU-h`). Downstream RTX 4090 GPU execution budget is `16.40 GPU-h` (`14.10 GPU-h` SPO-GCMC + `2.30 GPU-h` `MACE-POLAR-1M` and `UMA` explicit `6.0 angstrom` shell batch; `~16.4 h` on 1× 4090, `~4.1 h` on 4× 4090, `~2.1 h` on 8× 4090).

## Subagent Decomposition & Disjoint Boundaries

Every subagent logged in `research/subagents.jsonl` declares all four brief fields (`objective`, `output_format`, `tools_and_sources`, `task_boundaries`) and owns strictly disjoint paths in wave 1.

| id | wave | effort_tier | objective | output_format | tools_and_sources | owned_paths | excluded_paths | max_tool_calls |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `sa_waterset_shells` | 1 | `comparison` | Stage 76 `water_set` complexes across 8 targets with `6.0 angstrom` shell metadata, deterministic seeds, Guard-8 budgets, and seeded Gaussian null | Python script + 76-row CSV | `water_regime_atlas/data/waterset_targets.csv`, `waterset_edges.csv` | `scripts/stage_waterset_shells.py`, `data/waterset_76_shells.csv` | `sa_cry_shells` and `sa_controls` paths | 14 |
| `sa_cry_shells` | 1 | `comparison` | Stage 18 strictly deposited RCSB PDB CRY1/CRY2 structures (10 CRY1, 8 CRY2) excluding 6 quarantined non-PDB entries | Python script + 18-row CSV | `cry1_cry2_paper_deck_and_data_2026-12-23.zip` (`verified_structures_24.csv`) | `scripts/stage_cry_shells.py`, `data/cry_18_shells.csv` | `sa_waterset_shells` and `sa_controls` paths | 14 |
| `sa_controls` | 1 | `comparison` | Build validator, 8 planted bad fixtures, 8 clean fixtures (with `k_packed`), and 8 rigid `+2.50 angstrom` PDB round-trip checks | Python script + three 8-row CSVs | `validate_shell_fixture`, PDB fixed-column formatter | `scripts/stage_controls.py`, `data/planted_shell_defects_8.csv`, `data/clean_shell_fixtures_8.csv`, `data/offset_ka_8.csv` | `sa_waterset_shells` and `sa_cry_shells` paths | 14 |

## Phase Summaries & Checkpoints

- **Wave 0 (Init):** Project initialized with `[research]` schema and external memory.
- **Wave 1 (Staging & Controls):** Authored disjoint scripts for `water_set` (76 complexes), strict-PDB CRY1/CRY2 (18 deposited entries, 6 quarantined excluded), and two-sided controls plus `+2.50 angstrom` PDB round-trip offset recovery. No MD or QM energies fabricated.
- **Wave 2 (Adjudication & Pre-Flight Gates):** Run `snakemake -n && snakemake -c1`, answer open `Q_*` questions via `claimcheck.propose`, and verify all 5 gates exit 0 (`validate`, `scrutiny`, `grading`, `multi_agent_research` 12/12 PASS, `pytest`).
- **Wave 3 (Pending RTX 4090 GPU Launch):** Execute `cluster/LAUNCH_4090.md` (`16.40 GPU-h` on `j0`/`j1`) and promote `context.pending.toml` (`family = "explicit_shell_f5"`).

## Citation & End-State Verification Checklist

- [x] Every `[[relationships]]` block has `[relationships.evidence]` with `source`, `locator`, and `extracted_by`.
- [x] All 5 datasets are produced by Snakemake rules (`origin = "computed"`) with zero empty/NaN cells.
- [x] Both `_CONTROL` and `_KNOWN_ANSWER` claims (plus `SHELL_OFFSET_KNOWN_ANSWER`) are registered.
- [x] `context.pending.toml` pre-registers post-GPU `spearman_difference`, `mae_difference`, and `delta3` claims under `family = "explicit_shell_f5"`.
- [x] `cluster/LAUNCH_4090.md` records `jobreg.py submit` and `claimcheck.launchcheck --after 60 --early` commands for RTX 4090 (`j0`/`j1`).
- [x] `python3 -m claimcheck.validate . --check` exits 0.
- [x] `snakemake -n && snakemake -c1` completes with `.snakemake/metadata` checkpoints.
- [x] `python3 -m claimcheck.scrutiny . --check` exits 0 with 0 warnings.
- [x] `python3 -m claimcheck.grading . --check` exits 0.
- [x] `check_bestpractices.py --paper multi_agent_research --root .` reports 12/12 PASS.
- [x] `pytest -q tests` exits 0.
