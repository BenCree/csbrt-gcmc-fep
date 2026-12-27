# Research Plan: gci_flexible_pocket_and_480cyc_closure

> Schema: `anthropic-multi-agent-research-v1` · Source: https://www.anthropic.com/research/multi-agent-research-system
> Persist the plan here before spawning subagents so context truncation (>200k tokens)
> never loses the strategy, boundaries, or pre-registered hypotheses.

## Research Question & Effort Tier

- **Question:** Does releasing the gating sidechain (`Trp399` in CRY1 `6KX4`/`7DLI`; `Trp417` in CRY2 `4I6E`/`7EJ9`) alter 44-window x 100-cycle active-wall GCI free energies (Arm 4B, 32 tasks, `68.80 GPU-h`), and does scaling bidirectional wet/dry SPO-GCMC to 44-window x 480-cycle close hysteresis within [-0.5, 0.5] kcal/mol with low-B leak below 0.10 waters across EV-A71 `HS001`, CRY1 `7DLI`, and CRY2 `7V8Z` (Arm 4A, 32 tasks, `160.00 GPU-h`)? This CPU phase verifies every staged manifest, Guard-8 budget, rigid offset recovery, and 8+8 validator control without fabricating GPU simulation results.
- **Effort tier:** `comparison` (4 disjoint Wave-1 subagents: CRY1 Arm 4B, CRY2 Arm 4B, EV-A71/CRY1/CRY2 Arm 4A, and controls/offset recovery).
- **Token economics:** parallel fan-out isolates four independent staging scripts and CSV bundles with zero shared write targets, matching the `comparison` tier cap (`max_subagents = 4`, `max_tool_calls = 14`).

## Pre-Registered Lab-Book Plan

1. **Question & decision rule:** CPU staging passes when all 64 staged rows satisfy PDB-only allowlisting, unique RNG seeds, 44-window Adams-B containment (`max_db_dense <= 0.875`), solute clearance >= 2.0 A, SHA-256 input pinning, and Guard-8 GPU-hour reconciliation (`abs(gpu_hours - wall_seconds * gres_gpu / (3600 * k_packed)) < 1e-6`), while 8 of 8 planted defective fixtures are refused (`falsely_accepted = 0`), 8 of 8 clean fixtures are accepted (`accepted_ok = 1`), and rigid sphere offsets recover mean `+2.50` angstrom. Post-GPU scientific outcomes remain pre-registered in `context.pending.toml` (`family = "gci_f4"`).
2. **Files, rows & independent unit (`resampling_unit`):**
   - `data/cry1_flex_16.csv`: 16 rows (`task_uid`), 8 rigid vs `Trp399`-free pairs across `6KX4` and `7DLI`.
   - `data/cry2_flex_16.csv`: 16 rows (`task_uid`), 8 rigid vs `Trp417`-free pairs across `4I6E` and `7EJ9`.
   - `data/hyst_480cyc_32.csv`: 32 rows (`task_uid`), 16 EV-A71 `HS001` + 8 CRY1 `7DLI` + 8 CRY2 `7V8Z` wet/dry paired tasks.
   - `data/planted_gci_bad_8.csv`: 8 rows (`fixture_id`), planted defective fixtures.
   - `data/clean_gci_fixtures_8.csv`: 8 rows (`fixture_id`), clean fixtures.
   - `data/wall_offset_ka_8.csv`: 8 rows (`case_id`), rigid 3D sphere-offset recoveries.
3. **Method & estimator choices:** `binomial_count` for staging, Guard-8, clean acceptance, and planted-bad refusal invariants; `mean` for `WALL_OFFSET_KNOWN_ANSWER` (`claimed = 2.50` angstrom) and `RANDOM_GAUSSIAN_NULL_CONTROL` (`claimed_range = [-0.75, 0.75]` kcal/mol). Post-GPU `context.pending.toml` uses exact `sign_flip_mean` over `pair_id` for hysteresis closure and flexible-vs-rigid Trp shifts.
4. **Named controls:** `PLANTED_BAD_REFUSED_CONTROL`, `RANDOM_GAUSSIAN_NULL_CONTROL`, `WALL_OFFSET_KNOWN_ANSWER`, `CLEAN_FIXTURES_PASS_KNOWN_ANSWER`, plus per-manifest `*_STAGE_KNOWN_ANSWER` and `*_GUARD8_KNOWN_ANSWER`.
5. **Units & sign conventions:** Boolean checks and leak counts use `1`; lengths and offsets use `angstrom`; synthetic null and free-energy shifts use `kcal/mol` (negative = more favorable hydration); budgeted GPU costs use `h` and wall times use `s`.
6. **Expected cost:** CPU staging finishes in < 5 s locally. Production RTX 4090 budget: `68.80 GPU-h` for Arm 4B (`k = 6` packed, `2.15 GPU-h/task`) plus `160.00 GPU-h` for Arm 4A (`k = 4` packed, `5.00 GPU-h/task`) = `228.80 GPU-h` total.

## Subagent Decomposition & Disjoint Boundaries

| id | wave | effort_tier | objective | output_format | tools_and_sources | owned_paths | excluded_paths | max_tool_calls |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `sa_cry1_flex_gci` | 1 | `comparison` | Stage 16 Arm 4B CRY1 rigid vs `Trp399`-free tasks from deposited PDB `6KX4` and `7DLI` | Python script + 16-row CSV (zero NaN) | `write_to_file`, primary zip (`staged_b1b2_72_manifest.csv`, `staged_fad_gci_48_manifest.csv`, `pdb_b1b2_44win_windows_long.csv`) | `scripts/stage_cry1_flex.py`, `data/cry1_flex_16.csv` | all other 3 agents' scripts and CSVs | 14 |
| `sa_cry2_flex_gci` | 1 | `comparison` | Stage 16 Arm 4B CRY2 rigid vs `Trp417`-free tasks from deposited PDB `4I6E` and `7EJ9` | Python script + 16-row CSV (zero NaN) | `write_to_file`, primary zip (`staged_b1b2_72_manifest.csv`, `pdb_b1b2_44win_windows_long.csv`) | `scripts/stage_cry2_flex.py`, `data/cry2_flex_16.csv` | all other 3 agents' scripts and CSVs | 14 |
| `sa_480cyc_hyst` | 1 | `comparison` | Stage 32 Arm 4A bidirectional wet/dry 480-cyc SPO-GCMC tasks across EV-A71 `HS001`, CRY1 `7DLI`, and CRY2 `7V8Z` | Python script + 32-row CSV with seeded null | `write_to_file`, primary zip (`r2_gpu_task_receipts_16.csv`, `staged_fad_gci_48_manifest.csv`, `fad_gci_tasks_48.csv`), `ev71_gci_titration_pilot/data/mapped_centre.json` | `scripts/stage_hyst_480cyc.py`, `data/hyst_480cyc_32.csv` | all other 3 agents' scripts and CSVs | 14 |
| `sa_controls` | 1 | `comparison` | Implement receipt/wall validator for 8 planted bad + 8 clean fixtures and 8 rigid 3D sphere-offset recoveries centered at `+2.50` A | Python script + three 8-row CSVs | `write_to_file`, primary zip (`staged_b1b2_72_manifest.csv`, `staged_fad_gci_48_manifest.csv`), `ev71_gci_titration_pilot/data/mapped_centre.json` | `scripts/stage_controls.py`, `data/planted_gci_bad_8.csv`, `data/clean_gci_fixtures_8.csv`, `data/wall_offset_ka_8.csv` | all other 3 agents' scripts and CSVs | 14 |

## Phase Summaries & Checkpoints

- **Wave 0 (Init):** Experiment initialized with `[research]` schema (`anthropic-multi-agent-research-v1`) and external memory.
- **Wave 1 (CPU Staging & Controls):** All 4 disjoint scripts generated 6 CSVs (64 staged GPU tasks + 8 bad + 8 clean + 8 offset recovery rows) via `snakemake -c1` with durable `.snakemake/metadata/` checkpoints, zero empty/NaN cells, zero quarantined non-PDB structures, and exact Guard-8 RTX 4090 budgets (`68.80 GPU-h` Arm 4B + `160.00 GPU-h` Arm 4A).
- **Pending Wave 2 (RTX 4090 GPU Execution):** Launch via `cluster/LAUNCH_4090.md` using `jobreg.py submit` and `launchcheck --after 60 --early`; promote `context.pending.toml` once all 64 receipts pass verification.

## Citation & End-State Verification Checklist

- [x] Every `[[relationships]]` block has `[relationships.evidence]` with `source`, `locator`, and `extracted_by` pointing at a primary source or exact rule/file.
- [x] Zero `manual` datasets required (all 6 CSVs are reproducibly `computed` by Snakemake from pinned read-only primary inputs).
- [x] Both `_CONTROL` and `_KNOWN_ANSWER` claims are registered (`PLANTED_BAD_REFUSED_CONTROL`, `RANDOM_GAUSSIAN_NULL_CONTROL`, `WALL_OFFSET_KNOWN_ANSWER`, `CLEAN_FIXTURES_PASS_KNOWN_ANSWER`, plus staging/Guard-8 known answers).
- [x] `python3 -m claimcheck.validate . --check` exits 0.
- [x] `snakemake -n && snakemake -c1` completes with `.snakemake/metadata/` checkpoints.
- [x] `python3 -m claimcheck.scrutiny . --check` reports zero unresolved defects.
- [x] `python3 -m claimcheck.grading .` verifies quotable outputs and `results/graph.ttl`.
- [x] `python3 /home/antigravity/BenCree/claimcheck/check_bestpractices.py --paper multi_agent_research --root .` passes 12/12 checks.
