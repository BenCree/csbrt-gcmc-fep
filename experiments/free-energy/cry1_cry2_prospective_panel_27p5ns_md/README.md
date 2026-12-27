# cry1_cry2_prospective_panel_27p5ns_md (`F1`)

Pre-registered staging, control verification, and RTX 4090 launch package for Experiment `F1`: an explicit-water `5.0 ns` pre-gate (`k = 4` packed, `20.16 GPU-h`) followed by `27.5 ns` coupled SPO-GCMC+MD (`k = 2` packed to unpacked, `117.60–162.24 GPU-h`) across **16 strictly PDB-only complexes** (`8` CRY1 + `8` CRY2, clearing Guard 6 `N >= 8` per isoform) × `3` independent SPO seeds = **48 runs**.

> **Status:** Staged and control-verified only. **No new GPU MD trajectories have been executed or fabricated.** Post-GPU acceptance and paired claims live in `context.pending.toml` and are surfaced as `untested` in `results/belief.json`.

## Panel Selection (Read from Primary Deliverable Zip)

Source archive: `deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` (`pdb_dual_isoform_minimax_pareto_shortlist.csv`, `pdb_cry1_three_top10_lists.csv`, `pdb_cry2_three_top10_lists.csv`, `pdb_cry1_candidates_scored.csv`, `pdb_cry2_candidates_scored.csv`, `pdb_only_structures_18.csv`, `staged_cohort_12.csv`).

| Manifest | Isoform | Complex ID | Compound | PDB (`structure_id`) | Role | `n_heavy` | `packing_fraction` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `data/pareto_cry1_12.csv` | CRY1 | `CRY1_ITBM_13188` | `ITBM_13188` | `7DLI` (`cry1_7dli`) | `pareto_rank1` | 23 | 0.7579 |
| `data/pareto_cry1_12.csv` | CRY1 | `CRY1_ITBM_12395` | `ITBM_12395` | `7DLI` (`cry1_7dli`) | `pareto_rank2` | 17 | 0.5833 |
| `data/pareto_cry1_12.csv` | CRY1 | `CRY1_ITBM_04960` | `ITBM_04960` | `7DLI` (`cry1_7dli`) | `pareto_rank3` | 18 | 0.6124 |
| `data/pareto_cry1_12.csv` | CRY1 | `CRY1_KL001` | `KL001` | `7DLI` (`cry1_7dli`) | `crystal_control` | 28 | 0.7953 |
| `data/pareto_cry2_12.csv` | CRY2 | `CRY2_ITBM_13188` | `ITBM_13188` | `7EJ9` (`cry2_7ej9`) | `pareto_rank1` | 23 | 0.5832 |
| `data/pareto_cry2_12.csv` | CRY2 | `CRY2_ITBM_12395` | `ITBM_12395` | `7V8Z` (`cry2_7v8z`) | `pareto_rank2` | 17 | 0.7839 |
| `data/pareto_cry2_12.csv` | CRY2 | `CRY2_ITBM_04960` | `ITBM_04960` | `7V8Z` (`cry2_7v8z`) | `pareto_rank3` | 18 | 0.8178 |
| `data/pareto_cry2_12.csv` | CRY2 | `CRY2_SHP656` | `SHP656` | `7V8Z` (`cry2_7v8z`) | `crystal_control` | 25 | 0.9593 (exempt) |
| `data/probes_cry1_12.csv` | CRY1 | `CRY1_ITBM_05169` | `ITBM_05169` | `7DLI` (`cry1_7dli`) | `network_rank1` | 17 | 0.5833 |
| `data/probes_cry1_12.csv` | CRY1 | `CRY1_ITBM_07761` | `ITBM_07761` | `7DLI` (`cry1_7dli`) | `prolif_mimic_rank1` | 18 | 0.6124 |
| `data/probes_cry1_12.csv` | CRY1 | `CRY1_ITBM_31109` | `ITBM_31109` | `7DLI` (`cry1_7dli`) | `labile_replacement_rank1` | 18 | 0.6124 |
| `data/probes_cry1_12.csv` | CRY1 | `CRY1_ITBM_12774` | `ITBM_12774` | `7DLI` (`cry1_7dli`) | `top3_assay_rank2` | 20 | 0.6706 |
| `data/probes_cry2_12.csv` | CRY2 | `CRY2_ITBM_12687` | `ITBM_12687` | `7V8Z` (`cry2_7v8z`) | `network_and_labile_rank1` | 18 | 0.8178 |
| `data/probes_cry2_12.csv` | CRY2 | `CRY2_ITBM_06939` | `ITBM_06939` | `7V8Z` (`cry2_7v8z`) | `prolif_mimic_rank1` | 17 | 0.7839 |
| `data/probes_cry2_12.csv` | CRY2 | `CRY2_ITBM_33046` | `ITBM_33046` | `7V8Z` (`cry2_7v8z`) | `network_and_labile_rank2` | 18 | 0.8178 |
| `data/probes_cry2_12.csv` | CRY2 | `CRY2_ITBM_09932` | `ITBM_09932` | `7V8Z` (`cry2_7v8z`) | `top3_assay_rank3` | 17 | 0.7839 |

All 14 ITBM candidates and `KL001` satisfy `packing_fraction <= 0.85`; native crystal ligand `SHP656` in `7V8Z` has `packing_fraction = 0.9593` and is explicitly marked `is_crystal_control = 1` (recorded verbatim, never filtered or altered).

## Compute Budget (Guard 8, RTX 4090)

- `5.0 ns` pre-gate (`k = 4` packed, `0.42 GPU-h/run` × `48`): `20.16 GPU-h` (`~20.2 h` on 1× 4090, `~5.0 h` on 4× 4090).
- `27.5 ns` coupled SPO-GCMC+MD (`k = 2` packed `2.45 GPU-h/run` to unpacked `3.38 GPU-h/run` × `48`): `117.60–162.24 GPU-h` (`4.9–6.8 d` on 1× 4090, `1.2–1.7 d` on 4× 4090).
- Launch playbook: `cluster/LAUNCH_4090.md`.

## Power Floor Note for `N = 12` Binomial Claims

At `N = 12`, the exact two-sided 95% Clopper-Pearson interval for `12/12` runs from `0.7354` to `1.0000`, which straddles `0.75`. Per-manifest `binomial_count` claims in `context.toml` therefore use `claimed_range = [0.70, 1.0]`, while `tests/test_prospective_panel_27p5ns.py` verifies all `48/48` pooled invariants.

## Verification Commands

```bash
snakemake -n && snakemake -c1
python3 -m claimcheck.validate . --check
python3 -m claimcheck.scrutiny . --check
python3 -m claimcheck.grading .
python3 /home/antigravity/BenCree/claimcheck/check_bestpractices.py --paper multi_agent_research --root .
pytest -q tests
```
