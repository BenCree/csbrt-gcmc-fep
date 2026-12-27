# Programme Plan

The central question is whether grand-canonical pocket hydration (`SPO-GCMC`, active-boundary `GCI REX`, and interleaved alchemical `SPO-GCMC` inside `OpenFE 1.10.0`) improves water-network thermodynamics, prospective cryptochrome lead triage, and relative binding free-energy accuracy over dry solvation and rigid crystal baselines.

## Completed Milestone: Dec 23 Release (`PR #3`, commit `76e71d4`)

PR #3 merged `release/cry1-cry2-paper-deck-2026-12-23` (`9c31648`) into `main` (`76e71d4`), delivering:

- **PDB-only CRY1/CRY2 manuscript** (`deliverables/revised_paper_2026-12-15/cry1_cry2_water_lead_paper.pdf`, `experiments/free-energy/cry1_cry2_water_lead_paper/`): strict 18-crystal deposited RCSB cohort (10 CRY1, 8 CRY2; 6 unpublished structures quarantined), E1–E6 defense studies, and Guard-8 GPU-hour reconciliation (`2,719.87 GPU-h` completed / `2,907.98 GPU-h` all attempts across 17 upstream paper experiments in `cry1_cry2_paper_gpu_cost`).
- **22-slide RIKEN deck** (`deliverables/cry1_cry2_water_lead_deck.pptx` / `.pdf`, `experiments/free-energy/cry1_cry2_water_lead_deck/`): byte-identical deliverables, 22/22 rendered PNGs and packets, `17/17 agrees` on structural/token Claimcheck claims.
- **35-experiment verified data archive** (`deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip`): `726/726` SHA-256 manifest entries verified, including the completed `385`-leg Hsp90 `3RLP` OpenFE Stage-2 campaign (`hsp90_3rlp_openfe`, `1,097.10 GPU-h`).
- **Multi-agent planning adoption (`BenCree/claimcheck@d917d71`)**: All 7 follow-up directories below are initialized under `anthropic-multi-agent-research-v1` (`bestpractices/multi_agent_research.py`, `mar-01`..`mar-12`), staged via disjoint Wave-1 parallel subagents (`research/subagents.jsonl`), backed by `research/plan.md`, `context.pending.toml`, `[belief]` edges, `cluster/LAUNCH_4090.md`, and verified `12/12 PASS` on `multi_agent_research` with `0` validation errors and `0` scrutiny warnings.

## Empirical RTX 4090 (`thira` `j0`/`j1`, 24 GB) Throughput Baseline

Reconciled strictly under Guard 8 (`gpu_hours = wall_seconds * gres_gpu / (3600 * k_packed)`) from `experiments/free-energy/cry1_cry2_paper_gpu_cost/data/raw_sacct_thira.psv` and `docs/GPU_COST_RECONCILED_2026-12-02.md`:

| Workload | Empirical `j0`/`j1` RTX 4090 Rate | Source Jobs |
|---|---|---|
| `1.0 ns` NPT receptor prep | `0.115 GPU-h`/structure (~7 min) | `cry12-ver24` (`n=6`) |
| `MACE-POLAR-1M` + `UMA` 3-body / LOWO batch | `0.12 GPU-h`/batch (~7 min) | `cry12-brqm8` (`n=5`) |
| `5.0 ns` SPO-GCMC + MD (`1,250 cyc`, `k=4` packed) | `0.42 GPU-h`/run | `E4` scaled to 4090 |
| `27.5 ns` coupled SPO-GCMC + MD lead trajectory | `2.45 GPU-h` (`k=2`) to `3.38 GPU-h` (`k=1`) | `cry12-champ24` (`n=8`) |
| `44-win × 100-cyc` active-wall GCI REX (`k=6` packed) | `2.15 GPU-h`/task | `fad_gci_48` + `B1B2` scaled |
| `44-win × 240-cyc` / `480-cyc` bidirectional SPO-GCMC (`k=4..6`) | `2.50` / `5.00 GPU-h`/task | `R2` scaled to 4090 |
| `OpenFE 1.10.0` HREX RBFE (`6.0 ns/win`, `11` win, GCMC off) | `3.42 GPU-h`/task (`~6.6 h` at `22` win) | `hsp90-of-full` (`n=53`) |
| `OpenFE` HREX + interleaved bound SPO-GCMC (`2.34×`) | `4.00 GPU-h` (`2.5 ns/win`) · `8.00 GPU-h` (`5.0 ns/win`) | `j` node `fep_ab` on/off ratio |

## Multi-Agent Follow-Up Roadmap (`anthropic-multi-agent-research-v1`)

All 7 directories live under `experiments/free-energy/<slug>/` with pre-registered post-execution claims in `context.pending.toml` and `jobreg.py`/`claimcheck.launchcheck` launch sheets in `cluster/LAUNCH_4090.md` (for GPU campaigns `F1`–`F5`).

| ID | Directory (`experiments/free-energy/...`) | Effort Tier & Wave-1 Fan-Out | Pre-Adjudicated Staging Status | Key Open Issue / Supersedes Edge | 4090 GPU-h | 1× 4090 ETA | 4× 4090 ETA | 8× 4090 ETA |
|---|---|---|---|---|---|---|---|---|
| `F6a` | `cry1_cry2_circadian_assay_prereg` | `comparison` (`2` subagents) | `9/9 agrees`, `12/12` MAR, `2/2` proposals answered | Blinded `16`-slot (`8` CRY1 + `8` CRY2) `Per2-dLuc`, `CRY1-FLAG3`, DSF/SPR, X-ray pre-reg | `0.00` | CPU (~10 min) | CPU | CPU |
| `F6b` | `cry1_cry2_deck_figure_token_parity` | `comparison` (`3` subagents) | `4/5 agrees`, `1 refuted` (`13/21`), `12/12` MAR, `3/3` proposals answered | Live AST/regex audit caught `8/21` slides with hardcoded/mismatched plot values (`s04, s05, s06, s08, s10, s18, s20, s22`); `figure_script_parity` `falsified` in `belief.json` | `0.00` | CPU (~20 min) | CPU | CPU |
| `F5` | `polarizable_explicit_shell_vs_obc2_bench` | `comparison` (`3` subagents) | `8/8 agrees`, `12/12` MAR, `1/1` proposals answered | `explicit_6a_shell_polarizable` `supersedes` `single_frame_polarizable_obc2` (`76` `water_set` + `18` PDBs) | `16.40` | `~16.4 h` | `~4.1 h` | `~2.1 h` |
| `F1` | `cry1_cry2_prospective_panel_27p5ns_md` | `complex` (`5` subagents) | `13/13 agrees`, `12/12` MAR, `2/2` proposals answered | `16` complexes (`8` CRY1 + `8` CRY2) × `3` seeds = `48` tasks; `5.0 ns` gate then `27.5 ns` full | `20.16` (gate)<br>`117.60–162.24` (full) | `~20.2 h` (gate)<br>`4.9–6.8 d` (full) | `~5.0 h` (gate)<br>`1.2–1.7 d` (full) | `~2.5 h` (gate)<br>`14.7–20.3 h` (full) |
| `F4` | `gci_flexible_pocket_and_480cyc_closure` | `comparison` (`4` subagents) | `6/10 agrees`, `4/10 unverifiable` (`n=16` CP lower bound vs `0.80`), `12/12` MAR, `9/9` proposals answered | `flex_sidechain_active_wall_gci` `supersedes` `backbone_restrained_single_frame_gci`; Arm 4B `32` flex tasks + Arm 4A `32` `480-cyc` tasks | `68.80` (4B flex)<br>`160.00` (4A 480-cyc) | `~2.9 d` (4B)<br>`~6.7 d` (4A) | `~17.2 h` (4B)<br>`~1.7 d` (4A) | `~8.6 h` (4B)<br>`~20.0 h` (4A) |
| `F2` | `cry1_cry2_trp399_ensemble_bedroc_rescue` | `complex` (`5` subagents) | `13/13 agrees`, `12/12` MAR, `2/2` proposals answered | `trp399_rotamer_ensemble_score` `supersedes` `rigid_0p85_crossdock_shyd` (`252` clusters × `4` basins = `1,008` tasks) | `82.80` | `~3.5 d` | `~20.7 h` | `~10.4 h` |
| `F3` | `openfe_interleaved_spo_rbfe` | `complex` (`5` subagents) | `20/20 agrees`, `12/12` MAR, `2/2` proposals answered | `interleaved_spo_hrex` `supersedes` `static_s0_seeded_hrex`; `13` Hsp90 edges (`39` tasks) + `16` neutral CRY1/CRY2 edges (`48` tasks) | `348.0` (`2.5 ns/win`)<br>`696.0` (`5.0 ns/win`) | `14.5 d` (`2.5 ns`)<br>`29.0 d` (`5.0 ns`) | `3.6 d` (`2.5 ns`)<br>`7.3 d` (`5.0 ns`) | `1.8 d` (`2.5 ns`)<br>`3.6 d` (`5.0 ns`) |

### Notable Staging Findings Surfaced Automatically

- **`F6b` live deck audit**: Verified exact line numbers in `experiments/free-energy/cry1_cry2_water_lead_deck/scripts/build_slide_figures.py` causing bullet-vs-figure drift (`s04` `r=0.99/0.81` vs `0.95`, `s05` `BRD4 intact`, `s06` hardcoded `[0.45, 0.80]`, `s08` `0.00 leak` / `monotonic`, `s10` `52°` cone vs `s09` `35°`, `s18` `0.84` vs `0.94/0.88`, `s20` `3.2°`/`-0.17` vs `4.65°`/`-0.07`, `s22` `ITBM_14823` isoform row mismatch & missing `ITBM_00155`).
- **`F3` charge-neutrality filter**: Excluded 6 non-zero formal-charge ITbM candidates (`ITBM_13188 +1`, `ITBM_31109 +1`, `ITBM_31978 -1`, `ITBM_32191 +2`, `ITBM_11435 +1`, `ITBM_13863 +1`) from the CRY1/CRY2 hub star maps so every alchemical edge preserves exact `chg_diff == 0` vs neutral `KL001` and `SHP656`.
- **`F2` source-annotation notes**: Preserved literal `source_trp_rotamer = "Trp417-in"` for `7EJ9` (`TH301`, `527.11 Å³`) while grouping it in the `Trp-out` ensemble slot, and tagged `butina_c4625` / `butina_c4626` pending RCSB-only ligand substitution.
- **`F4` Guard-6 finite-sample honesty**: Left pre-registered `[0.80, 1.0]` staging bounds untouched at `n=16` (`16/16` exact Clopper-Pearson lower bound `0.794093`), documenting `n >= 17` resolution in `results/proposals.json`.

## Phased Execution Schedule on RTX 4090

| Phase | Included Campaigns | Total 4090 GPU-h | 1× 4090 Wall Clock | 4× 4090 Wall Clock | 8× 4090 Wall Clock |
|---|---|---|---|---|---|
| **Phase 1 (Immediate / Weekend)** | `F6a`, `F6b`, `F5`, `F1` (`5.0 ns` gate) | **`36.56 GPU-h`** | `~1.5 d` | `~9.1 h` | `~4.6 h` |
| **Phase 2 (Core Cryptochrome)** | `F1` (`27.5 ns` full), `F4B` (flex GCI), `F2` (4-state ensemble) | **`269.20–313.84 GPU-h`** | `11.2–13.1 d` | `2.8–3.3 d` | `1.4–1.6 d` |
| **Phase 2b (Optional Hysteresis Closure)** | `F4A` (`480-cyc` wet/dry bidirectional) | **`+160.00 GPU-h`** | `+6.7 d` | `+1.7 d` | `+20.0 h` |
| **Phase 3 (Dynamic Alchemical SPO-RBFE)** | `F3` Stage 3A (`3RLP`) + Stage 3B (`CRY1`/`CRY2`) | **`348.0 GPU-h`** (`2.5 ns`)<br>**`696.0 GPU-h`** (`5.0 ns`) | `14.5 d` (`2.5 ns`)<br>`29.0 d` (`5.0 ns`) | `3.6 d` (`2.5 ns`)<br>`7.3 d` (`5.0 ns`) | `1.8 d` (`2.5 ns`)<br>`3.6 d` (`5.0 ns`) |
| **Grand Total** | All 7 campaigns (`2.5 ns` excl. `F4A` .. `5.0 ns` incl. `F4A`) | **`653.76–1,206.40 GPU-h`** | `27.2–50.3 d` | `6.8–12.6 d` | `3.4–6.3 d` |

## Open Decisions Requiring Owner Input

1. **Prioritize Phase 1 GPU launch on `thira` (`j0`/`j1`)**: Approve launching `F5` (`16.40 GPU-h`) and `F1` `5.0 ns` pre-gate (`20.16 GPU-h`) via `jobreg.py submit` + `claimcheck.launchcheck --after 60 --early`.
2. **`F6b` deck v2 rebuild**: Approve editing `experiments/free-energy/cry1_cry2_water_lead_deck/scripts/build_slide_figures.py` and `config/slides_blueprint_16.toml` to resolve all 8 audited bullet-vs-figure defects and replace `"Presenter to be decided"` on Slide 1.
3. **`F4A` (`480-cyc`) & `F3` window length**: Decide whether to include optional `F4A` (`+160.00 GPU-h`) and whether `F3` runs at `2.5 ns/win` (`348.0 GPU-h`) or `5.0 ns/win` (`696.0 GPU-h`).
4. **Legacy EV-A71 / `csbrt` maintenance**: Keep prior `PLAN.md` maintenance tasks active (refreshing stale pre-Dec-6 digests on `gcmc_fep_scatter`, `ev71_standard_accuracy`, `rowan_openbind_compare`, `fep_edge_filter_retrospective`, `fep_spread_weighted_fit_exploratory`; replacing remaining `/home/ben/code/al_mace` paths in `experiments/gcmc-miel/`; keeping `envs/*.explicit.txt` lockfiles synchronized).
