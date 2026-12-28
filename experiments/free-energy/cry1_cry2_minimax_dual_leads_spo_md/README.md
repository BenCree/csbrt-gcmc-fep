# CRY1 and CRY2 Minimax Dual-Isoform Leads Coupled 27.5 ns Water Sampling, 25.0 ns Dynamics, and Quantum Cutouts

**Stage-1 topology preparation and manifest verification are pre-registered** for six prospective CRY1 and CRY2 dual-isoform complexes plus two crystal controls. All evaluations score CRY1 (`cry1_7dli`) and CRY2 (`cry2_7v8z`) separately and never average across receptors.

## Cohort and Authorized Rule 6 Defaults

Three unsimulated Pareto-shortlisted dual-isoform ligands enter this study from `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/data/pdb_dual_isoform_minimax_pareto_shortlist.csv`.

- `ITBM_13188`: Pareto rank 1, 23 heavy atoms, net ligand charge `+1 e`, cluster `ecfp4_0p4_c0356`.
- `ITBM_15966`: Pareto rank 9, 18 heavy atoms, net ligand charge `0 e`, cluster `ecfp4_0p4_c0833`.
- `ITBM_18453`: Pareto rank 10, 17 heavy atoms, net ligand charge `0 e`, cluster `ecfp4_0p4_c0211`.
- Crystal positive controls in quantum cutouts: `KL001` (`cry1_7dli`) and `SHP656` (`cry2_7v8z`).

Every authorized Rule 6 choice and its physical implication are recorded below.

| Choice Topic | Chosen Default | Physical Implication |
| --- | --- | --- |
| CRY2 receptor structure | Standardize all three dual leads on `cry2_7v8z` (`SHP656` holo pocket) alongside `cry1_7dli` (`KL001` holo pocket). | Eliminates receptor-structure confounding across CRY2 leads; `ITBM_13188` starts at high packing (`0.9875`) in `cry2_7v8z`, testing `Trp417` induced-fit relaxation directly. |
| Backbone restraint `k_CA` | Set `k_CA = 0.0` kJ/(mol*nm^2) in both 27.50 ns coupled water sampling and 25.00 ns explicit-water dynamics. | Allows physical `Trp399` and `Trp417` lid rotation and pocket breathing while permitting unstable ligand poses to drift above 2.5 A RMSD. |
| Initial pocket hydration | Empty the 10.0 A sphere (`delete_initial_waters = True`) in Workload A; start Workload B from `spo_hydrated` with WA1 and WA2 occupied. | Workload A measures unbiased grand-canonical refilling of WA1 and WA2, while Workload B measures 25.00 ns kinetic retention of placed waters. |
| Stage-1 CPU relaxation | Run 1,500 minimization steps plus 4.0 ps (2,000 steps) restrained NPT relaxation on OpenMM CPU (`OPENMM_CPU_THREADS=4`). | Avoids GPU contention on `paros`; Chodera `detect_equilibration` (`statistical inefficiency` `g`) and 5.00 ns Workload B truncation remove residual solvent transients before downstream `pymbar` / `MBAR` analysis. |
| Isoform sample size | Report `N = 3` per isoform as an explicit `sign_flip_mean` power-floor check (`p_floor = 0.25`) and pool within each isoform with the 6 archived leads (`N = 9`, `p_floor = 0.00391`). | Respects the `N >= 6` significance floor at `alpha = 0.05` without ever averaging across CRY1 and CRY2; pooled `N = 9` combines 27.50/25.00 ns dual leads with 5.00 ns archived leads per receptor. |

## Stage-1 Adjudicated Claims

Every Stage-1 verdict comes from `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/results/claims.json`. Post-GPU Stage-2 claims wait in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/context.pending.toml`.

| Claim ID | Method | Unit | Dataset Path | Estimate | 95% CI (Unit) | p value | R^2 | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `ACT21_STAGE_KA1_all_6_minimax_complexes_neutral_and_wa1_wa2_verified_KNOWN_ANSWER` | `binomial_count` | `1` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/staged_cohort_6.csv` | 1.000000 | [0.540742, 1.000000] (`complex_id`) | 0.031250 | n/a | agrees |
| `ACT21_STAGE_KA2_all_14_gpu_manifest_tasks_valid_KNOWN_ANSWER` | `binomial_count` | `1` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/staged_all_tasks_14.csv` | 1.000000 | [0.768364, 1.000000] (`task_id`) | 0.000122 | n/a | agrees |
| `ACT21_STAGE_RC1_canonical_null_sign_flip_14_tasks_CONTROL` | `sign_flip_mean` | `1` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/staged_all_tasks_14.csv` | 0.039042 | [-0.131285, 0.196146] (`task_id`) | 0.661133 | n/a | agrees |
| `ACT21_STAGE_KA3_all_8_clean_receipt_fixtures_accepted_KNOWN_ANSWER` | `binomial_count` | `1` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/clean_receipt_fixtures_8.csv` | 1.000000 | [0.630583, 1.000000] (`fixture_id`) | 0.007812 | n/a | agrees |
| `ACT21_STAGE_FT1_zero_of_8_corrupt_receipt_fixtures_accepted_CONTROL` | `binomial_count` | `1` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/corrupt_receipt_fixtures_8.csv` | 0.000000 | [0.000000, 0.369417] (`fixture_id`) | 0.007812 | n/a | agrees |

## Stage-1 Figures and Outputs

- `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/figures/stage1_minimax_dual_staging.png`
- `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/figures/stage1_minimax_dual_staging.commentary.md`
- `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/results/claims.json`
- `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/results/graph.ttl`
- `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/results/dashboard.html`
- `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/results/proposals.json`
- `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/results/figures.zip`
