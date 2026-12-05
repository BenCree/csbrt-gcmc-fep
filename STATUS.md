# Programme Status

**The consolidated `csbrt` pipeline passes all unit tests and Stage-1 `openfe 1.10.0` validation, while no completed single-engine experiment yet isolates pre-perturbation water placement from dry solvation.** On EV-A71 2A, all 12 completed SOMD2 protocols seeded every replicate from one shared bound frame per edge with no unseeded control (`0 of 13`), and paired in-window GCMC differences track baseline replicate scatter (`rho = 0.631`) rather than separating from noise.

## Software and unit test status

Both OpenFE (`openfe2`) and Loch CUDA (`loch-cuda124`) environments pass the `csbrt` test suite at `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/tests` with zero failures.

| Environment | Python binary | Passed | Skipped | Failed | Scope verified |
|---|---|---|---|---|---|
| `openfe2` | `/home/ben/miniforge3/envs/openfe2/bin/pytest` | 41 | 1 | 0 | All OpenFE network, guard, seeding, system prep, and CPU dry-run tests; 1 `loch`/`sire` test skipped |
| `loch-cuda124` | `/home/ben/miniforge3/envs/loch-cuda124/bin/pytest` | 38 | 4 | 0 | All EV-A71 density, GCI REX, system prep, seeding, and non-OpenFE leg/audit tests; 4 `openfe` tests skipped |

## Adjudicated findings ledger

All estimates, 95% confidence intervals, resampling units, p values, R squared values, and verdicts below come directly from each experiment's `results/claims.json` file. Value, binomial-count, and paired-difference claims carry `n/a` for R squared where `claimcheck.relate` emits `null`.

### Consolidated workflow and `hsp90_kung` (3RLP) Stage-1 OpenFE validation

| Plain physical finding | Source directory (`ben@172.19.6.94:...`) | Estimate | 95% CI (resampling unit) | p value | R^2 | Verdict |
|---|---|---|---|---|---|---|
| `csbrt` validation passes on 8 of 8 `water_set` targets | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/csbrt_workflow_adoption` | 1.000 (8 of 8) | [0.631, 1.000] (8 `target`) | 0.00781 | n/a | `agrees` |
| `crystal_retained` preserves exact deposited water count | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/csbrt_workflow_adoption` | 1.000 (8 of 8) | [0.631, 1.000] (8 `target`) | 0.00781 | n/a | `agrees` |
| `unseeded_dry` retains 0 receptor waters | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/csbrt_workflow_adoption` | 0.0 molecules | [0.0, 0.0] (8 `target`) | n/a | n/a | `agrees` |
| Deterministic seed derivation is collision-free | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/csbrt_workflow_adoption` | 1.000 (8 of 8) | [0.631, 1.000] (8 `target`) | 0.00781 | n/a | `agrees` |
| Random draw vs edge count (random control) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/csbrt_workflow_adoption` | 0.217 | [-0.641, 0.899] (8 `target`) | 0.599 | 0.0470 | `unverifiable` |
| All 13 `hsp90_kung` edges stage in 3 OpenFE modes with 0 charge change | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe` | 1.000 (13 of 13) | [0.753, 1.000] (13 `edge_id`) | 0.000244 | n/a | `agrees` |
| Calibrated Loch S0 GCMC mean accepted transitions (floor >= 50) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe` | 469.625 moves | [427.375, 508.625] (8 `s0_run_id`) | n/a | n/a | `agrees` |
| Stage-1 OpenFE slice acceptance passes on 9 of 9 tasks (`4.44 GPU-h`) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe` | 1.000 (9 of 9) | [0.664, 1.000] (9 `task_id`) | 0.00391 | n/a | `agrees` |
| Stage-1 minimum adjacent overlap >= 0.03 (1 `gcmc_seeded` ring-breaking task below) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe` | 0.889 (8 of 9) | [0.518, 0.997] (9 `task_id`) | 0.0391 | n/a | `unverifiable` |
| Corrupted receipt refusal check (known answer) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe` | 1.000 (8 of 8) | [0.631, 1.000] (8 `fixture_id`) | 0.00781 | n/a | `agrees` |
| Clean receipt false-refusal check (control) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe` | 0.000 (0 of 8) | [0.000, 0.369] (8 `fixture_id`) | 0.00781 | n/a | `agrees` |
| Slice random draw vs ddG (random control) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe` | -0.0667 | [-0.893, 0.744] (9 `task_id`) | 0.888 | 0.00444 | `unverifiable` |
| Stage-2 `hsp90_kung` ligands valid 3D, neutral, no protein clash (`hsp90_3rlp_input_audit`: 14 claims, 12 `agrees`, 2 `unverifiable`) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit` | 1.000 (11 of 11) | [0.715, 1.000] (11 `ligand`) | 0.000977 | n/a | `agrees` |
| Stage-2 13 OpenFE edges connected, neutral, window-matched, and in closed cycles | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit` | 1.000 (13 of 13) | [0.753, 1.000] (13 `edge_id`) | 0.000244 | n/a | `agrees` |
| Stage-2 55 S0 Loch GCMC runs carry positive unique RNG seeds | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit` | 1.000 (55 of 55) | [0.935, 1.000] (55 `s0_task`) | 5.55e-17 | n/a | `agrees` |
| Stage-2 195 RBFE tasks carry unique seeds, 3.0 amu HMR at 4.0 fs, >= 1.5 nm padding | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit` | 1.000 (195 of 195) | [0.981, 1.000] (195 `rbfe_task`) | 3.98e-59 | n/a | `agrees` |
| Receptor, prmtop readback, S0, assay, and LiveCoMS protocol checks (11/12; prmtop residual +0.002 e) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit` | 0.917 (11 of 12) | [0.615, 0.998] (12 `check_id`) | 0.00635 | n/a | `unverifiable` |
| Planted defective input twins refused (control) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit` | 0.000 (0 of 10) | [0.000, 0.308] (10 `planted_id`) | 0.00195 | n/a | `agrees` |
| Inspection `.zip` archive groups pass `testzip()` CRC-32 and SHA-256 readback | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit` | 1.000 (11 of 11) | [0.715, 1.000] (11 `bundle_group`) | 0.000977 | n/a | `agrees` |
| Planted corrupted `.zip` twins refused (control) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit` | 0.000 (0 of 8) | [0.000, 0.369] (8 `planted_zip_id`) | 0.00781 | n/a | `agrees` |
| Protein heavy, hydrogen, and histidine tautomer parity holds across all 6 sources (`hsp90_3rlp_file_forensics`: 15 claims, 11 `agrees`, 3 `refuted`, 1 `unverifiable`) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_file_forensics` | 1.000 (219 of 219) | [0.983, 1.000] (219 `res_uid`) | 2.37e-66 | n/a | `agrees` |
| Ligand-water pairs under 2.0 A clash cutoff (`18` of `33` pairs) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_file_forensics` | 0.545 | [0.364, 0.697] (11 `ligand`) | n/a | n/a | `refuted` |
| Ligands clash-free against restored 3RLP crystal waters (`cmpd_7`, `cmpd_8`) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_file_forensics` | 0.182 (2 of 11) | [0.0228, 0.518] (11 `ligand`) | 0.0654 | n/a | `refuted` |
| Stage-1 OpenFE `hybrid_system.pdb` files carry `CRYST1` box lines | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_file_forensics` | 0.000 (0 of 9) | [0.000, 0.336] (9 `task_id`) | 0.00391 | n/a | `refuted` |
| Stage-1 OpenFE slice tasks free of `< 1.5` A initial clash | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_file_forensics` | 0.778 (7 of 9) | [0.400, 0.972] (9 `task_id`) | 0.180 | n/a | `unverifiable` |
| Planted defective PDB, SDF, and JSON files refused (control) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_file_forensics` | 0.000 (0 of 10) | [0.000, 0.308] (10 `planted_id`) | 0.00195 | n/a | `agrees` |
| Ray-traced `2400 x 1800` px PyMOL 3D PNG views pass size and non-blank checks (`hsp90_3rlp_pymol_visuals`: 7 claims, 7 `agrees`) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals` | 1.000 (8 of 8) | [0.631, 1.000] (8 `view_id`) | 0.00781 | n/a | `agrees` |
| Exported `.pse`, pocket cutout `.pdb`, and `.sdf` structures load cleanly | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals` | 1.000 (17 of 17) | [0.805, 1.000] (17 `artifact_id`) | 1.53e-05 | n/a | `agrees` |
| Exported individual SDF atom counts match source `ligands.sdf` (known answer) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals` | 1.000 | [1.000, 1.000] (11 `ligand`) | 0.0005 | 1.000 | `agrees` |
| Planted defective PNG, PDB, SDF, and PSE artifacts refused (control) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals` | 0.000 (0 of 8) | [0.000, 0.369] (8 `planted_id`) | 0.00781 | n/a | `agrees` |
| Focused PyMOL `.zip` archive groups pass `testzip()` CRC-32 and SHA-256 readback | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals` | 1.000 (11 of 11) | [0.715, 1.000] (11 `bundle_group`) | 0.000977 | n/a | `agrees` |
| Planted corrupted PyMOL `.zip` twins refused (control) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_pymol_visuals` | 0.000 (0 of 8) | [0.000, 0.369] (8 `planted_zip_id`) | 0.00781 | n/a | `agrees` |

### Water placement against deposited crystal waters and plain MD survival

| Plain physical finding | Source directory (`ben@172.19.6.94:...`) | Estimate | 95% CI (resampling unit) | p value | R^2 | Verdict |
|---|---|---|---|---|---|---|
| Placed water sites beat random points on F1 (free protein) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/gcmc_placement_f1` | 0.786 (11 of 14) | [0.571, 1.000] (14 `receptor`) | 0.0574 | n/a | `agrees` |
| Placed water sites beat polar-contact standard (frozen protein) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/gcmc_placement_f1` | 1.000 (4 of 4) | [1.000, 1.000] (4 `receptor`) | 0.125 | n/a | `agrees` |
| Mean F1 against deposited crystal waters (free protein) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/gcmc_placement_f1` | 0.244 | [0.155, 0.331] (14 `receptor`) | n/a | n/a | `agrees` |
| Deposited waters as self-prediction (known answer) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/gcmc_placement_f1` | 1.000 | [1.000, 1.000] (14 `receptor`) | n/a | n/a | `agrees` |
| Gaussian column vs F1 (random control, free protein) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/gcmc_placement_f1` | 0.535 | [-0.100, 0.955] (14 `receptor`) | 0.0560 | 0.286 | `unverifiable` |
| GCMC occupancy beats permutation null for MD water retention | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/gcmc_md_classification` | 0.889 (8 of 9) | [0.667, 1.000] (9 `receptor`) | 0.0391 | n/a | `agrees` |
| Mean Matthews correlation for MD site retention | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/gcmc_md_classification` | 0.174 | [0.0793, 0.280] (15 `receptor`) | n/a | n/a | `unverifiable` |

### EV-A71 2A SOMD2 campaign audit, scatter, accuracy, and paired GCMC A/B

| Plain physical finding | Source directory (`ben@172.19.6.94:...`) | Estimate | 95% CI (resampling unit) | p value | R^2 | Verdict |
|---|---|---|---|---|---|---|
| Bound-leg GCMC sampler was off in all completed protocols | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_fep_scatter` | 1.000 (12 of 12) | [0.735, 1.000] (12 `arm`) | 0.000488 | n/a | `agrees` |
| No completed EV-A71 protocol ran without GCMC seeding | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_fep_scatter` | 0.000 (0 of 13) | [0.000, 0.247] (13 `arm`) | 0.000244 | n/a | `agrees` |
| Replicates share identical starting bound coordinates | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_fep_scatter` | 1.000 (51 of 51) | [0.930, 1.000] (51 `edge`) | 8.88e-16 | n/a | `agrees` |
| Median between-replicate range across 51 edges | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_fep_scatter` | 0.332 kcal/mol | [0.248, 0.411] (51 `edge`) | n/a | n/a | `agrees` |
| Edges with replicate range exceeding 2 kcal/mol | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_fep_scatter` | 0.0980 (5 of 51) | [0.0326, 0.214] (51 `edge`) | 2.33e-09 | n/a | `agrees` |
| Median formal MBAR standard error (clustered on edge) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_fep_scatter` | 0.0686 kcal/mol | [0.0637, 0.0802] (51 `edge`) | n/a | n/a | `agrees` |
| Pooled standard series beats heavy-atom count (Spearman diff) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_standard_accuracy` | 0.601 | [0.0404, 1.050] (32 `ligand`) | 0.0350 | n/a | `refuted` |
| Pooled standard series minus Rowan docking (Spearman diff) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_standard_accuracy` | -0.129 | [-0.403, 0.101] (32 `ligand`) | 0.268 | n/a | `agrees` |
| Permuted experimental affinity (random control) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_standard_accuracy` | -0.0513 | [-0.414, 0.332] (32 `ligand`) | 0.793 | 0.00263 | `agrees` |
| Seeded rerun recovers 9 of 9 failing edges with 3 accepted replicates | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_seeded_replicates` | 1.000 (9 of 9) | [0.664, 1.000] (9 `edge_id`) | 0.00391 | n/a | `agrees` |
| Distinct S0 frames differ by mean 12.24 sites per ligand | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_seeded_replicates` | 12.24 sites | [11.49, 12.96] (25 `ligand`) | n/a | n/a | `agrees` |
| Paired GCMC on vs off Spearman rank agreement (claimed 1.0) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/gcmc-miel/gcmc_ab` | 0.685 | [0.496, 0.818] (51 `edge`) | 0.0005 | 0.470 | `refuted` |
| Paired GCMC on-off difference tracks replicate spread | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/gcmc-miel/gcmc_ab` | 0.631 | [0.416, 0.795] (51 `edge`) | 0.0005 | 0.398 | `refuted` |
| Paired Spearman change vs GCMC-off partner at 2.5 ns | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/gcmc-miel/gcmc_ab` | -0.143 | [-0.357, 0.0473] (51 `edge_id`) | 0.185 | n/a | `agrees` |
| Paired GCMC random control | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/gcmc-miel/gcmc_ab` | -0.0786 | [-0.339, 0.177] (51 `edge`) | 0.570 | 0.00619 | `agrees` |
| Retrospective edge filter vs random removal (Spearman p-share) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/fep_edge_filter_retrospective` | 0.208 | [0.175, 0.240] (529 `draw`) | n/a | n/a | `refuted` |
| Exploratory spread-weighted fit vs permuted weights (Spearman p-share) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/fep_spread_weighted_fit_exploratory` | 0.562 | [0.545, 0.578] (1,000 `draw`) | n/a | n/a | `refuted` |

### GCI titration, regime diagnostic, cross-engine `water_set`, and `gcmc-miel`

| Plain physical finding | Source directory (`ben@172.19.6.94:...`) | Estimate | 95% CI (resampling unit) | p value | R^2 | Verdict |
|---|---|---|---|---|---|---|
| Seed 1 low-B occupancy satisfies <= 0.10 waters leak bound | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_gci_titration_pilot` | 0.0240 waters | [0.0140, 0.0347] (15 `block`) | n/a | n/a | `agrees` |
| Pooled 2-seed GCI titration falsifies adjacent-window monotonicity | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_gci_titration_pilot` | 0.743 | [0.600, 0.886] (35 `pair`) | n/a | n/a | `refuted` |
| Shuffled second-seed GCI titration (random control) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_gci_titration_pilot` | -0.0313 | [-0.365, 0.319] (36 `window`) | 0.849 | 0.00098 | `agrees` |
| Archived independent 5 ns GCI sweeps fail strict monotonicity | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_regime_diagnostic` | 1.000 (9 of 9) | [0.664, 1.000] (9 `sweep_id`) | 0.00391 | n/a | `agrees` |
| GCI B-exchange prototype achieves >= 0.90 monotonic adjacent pairs | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_regime_diagnostic` | 1.000 | [1.000, 1.000] (35 `pair`) | n/a | n/a | `agrees` |
| Unrestrained 4.0 A bulk TIP3P sphere leaks > 0.50 waters at low B (`gci_hyperparam_calibration`: 18 claims, 9 `agrees`, 3 `refuted`, 6 `unverifiable`) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_hyperparam_calibration` | 1.000 (8 of 8) | [0.631, 1.000] (8 `seed_id`) | 0.00781 | n/a | `agrees` |
| Permeable minus restrained 4.0 A bulk TIP3P low-B occupancy excess | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_hyperparam_calibration` | 2.105 waters | [1.594, 2.765] (8 `seed_id`) | n/a | n/a | `agrees` |
| Impermeable 4.0 A bulk TIP3P sphere fails zero-transfer calibration (`|dG| <= 1.5 kcal/mol`) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_hyperparam_calibration` | 0.000 (0 of 8) | [0.000, 0.369] (8 `seed_id`) | 0.00781 | n/a | `refuted` |
| Impermeable 4.0 A bulk TIP3P sphere fails bulk density band (`7.5 to 10.2` waters) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_hyperparam_calibration` | 0.125 (1 of 8) | [0.00316, 0.527] (8 `seed_id`) | 0.0703 | n/a | `refuted` |
| Fast non-equilibrium B(t) switching creates per-window hysteresis on EV-A71 2A HS001 | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_hyperparam_calibration` | 1.109 waters | [0.924, 1.279] (36 `window`) | n/a | n/a | `agrees` |
| Slow B(t) switching (`25` vs `5` cycles/rung) reduces per-window hysteresis gap | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_hyperparam_calibration` | 0.417 waters | [0.243, 0.598] (36 `window`) | n/a | n/a | `agrees` |
| Raising GCMC attempts (`2,000` vs `400`) at `8.0 ps` fails to increase Chodera `Neff` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_hyperparam_calibration` | -4.475 | [-8.937, 0.224] (8 `seed_id`) | n/a | n/a | `refuted` |
| Chodera equilibration truncation shifts transition occupancy on HS001 | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_hyperparam_calibration` | 0.112 waters | [0.0495, 0.179] (8 `seed_id`) | n/a | n/a | `agrees` |
| Shuffled window order breaks hysteresis correlation (random control) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gci_hyperparam_calibration` | 0.126 | [-0.193, 0.439] (36 `window`) | 0.450 | 0.0159 | `agrees` |
| Active-GCMC FEP+ 21-4 lowers ligand RMSE vs dry OpenFE 2024 on `water_set` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/water_regime_atlas` | 0.875 (7 of 8) | [0.625, 1.000] (8 `target`) | 0.0703 | n/a | `agrees` |
| Cross-engine edge-error gap on labile and dewet structural edges | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/water_regime_atlas` | -0.452 kcal/mol | [-1.716, 0.0421] (4 `target`) | n/a | n/a | `unverifiable` |
| GCMC network rescore on A71EV2A does not beat dry MACE-OFF23 | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/gcmc-miel/miel_water_ab` | -0.251 | [-0.417, -0.0319] (175 `butina_cluster`) | 0.0445 | 0.0629 | `agrees` |
| Heavy-atom count baseline on A71EV2A | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/gcmc-miel/miel_water_ab` | 0.535 | [0.139, 0.679] (175 `butina_cluster`) | 0.0005 | 0.286 | `agrees` |

### Corpus consistency, manifest integrity, and protonation treatments

| Plain physical finding | Source directory (`ben@172.19.6.94:...`) | Estimate | 95% CI (resampling unit) | p value | R^2 | Verdict |
|---|---|---|---|---|---|---|
| EV-A71 within-ligand occupancy rank reproducibility across 6 replicas (`ev71_gcmc_consistency`: 20 claims, 17 `agrees`, 1 `refuted`, 2 `unverifiable`) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/corpus/ev71_gcmc_consistency` | 0.727 | [0.688, 0.764] (32 `ligand`) | n/a | n/a | `agrees` |
| EV-A71 localized spatial neighborhoods exceeding replicate noise | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/corpus/ev71_gcmc_consistency` | 0.294 | [0.118, 0.529] (17 `neighborhood_id`) | n/a | n/a | `agrees` |
| CRY1 AN139 crystal water recall >= 0.85 within 1.5 A across GRAND and LOCH | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/corpus/ev71_gcmc_consistency` | 0.938 (15 of 16) | [0.698, 0.998] (16 `replica`) | 0.000519 | n/a | `agrees` |
| CRY1 AN139 LOCH minus GRAND consensus site occupancy | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/corpus/ev71_gcmc_consistency` | 0.0161 | [-0.00689, 0.0404] (222 `site_uid`) | n/a | n/a | `agrees` |
| Literature SHA-256 verification (`gcmc_literature_and_manifests`: 11 adjudicated claims, 11 `agrees`; 10 pending `CC01..CC10` claims in `context.pending.toml`) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/corpus/gcmc_literature_and_manifests` | 1.000 (83 of 83) | [0.957, 1.000] (83 `doc_id`) | 2.07e-25 | n/a | `agrees` |
| Planted corruptions rejected by corpus verifiers (control) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/corpus/gcmc_literature_and_manifests` | 0.000 (0 of 12) | [0.000, 0.265] (12 `twin_id`) | 0.000488 | n/a | `agrees` |
| A71EV2A pH 8.0 vs pH 7.0 residue protonation state difference (`protonation_variant_spread`: 9 claims, 7 `agrees`, 1 `refuted`, 1 `unverifiable`) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/protonation_variant_spread` | 0.000 | [0.000, 0.000] (922 `structure`) | n/a | n/a | `refuted` |
| A71EV2A pH 5.0 minus pH 7.0 mean formal charge shift | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/protonation_variant_spread` | +4.377 e | [4.344, 4.411] (922 `structure`) | n/a | n/a | `agrees` |

## Measured GPU costs

All GPU-hour totals below are SLURM `sacct` wall-clock seconds multiplied by `gres/gpu` divided by 3600 (or measured workstation wall-clock batch time), reconciled in `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/docs/GPU_COST_RECONCILED_2026-12-02.md` and `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/cluster/LAUNCH_FULL_R5_OPENFE.md`.

| Campaign or run | Tasks completed | Measured GPU-h | Notes |
|---|---|---|---|
| EV-A71 S0 water placement (32 ligands x 6 replicas) | 192 of 192 | 152.60 | Median 2,745 s/task on `k`, `i`, `h` nodes |
| EV-A71 S1 standard series (no REX, 5 ns) | 153 of 156 | 566.85 | `bound` 385.54 + `free` 180.64 from logs |
| EV-A71 S2 `rex` | 138 of 156 | 402.36 | 18 free legs failed |
| EV-A71 S3 `rex2` | 156 of 156 | 365.65 | Complete 52-edge REX series |
| EV-A71 S4 `rex-lambda21` (8 edges, 21 windows) | 24 of 24 | 119.38 | 8 selected edges |
| EV-A71 failed or cancelled attempts | n/a | 143.00 | Includes PTX error 222 and aborted batches |
| EV-A71 GCMC on/off A/B (`fep_ab`, all conditions) | 360 | 912.77 | Whole-task GCMC multiplier is 2.39x (13,412 s vs 5,618 s) |
| EV-A71 GCI titration pilot (36 windows on `paros`) | 36 windows | 16.97 | 6 windows concurrent on one RTX 4000 Ada |
| `hsp90_kung` Stage-1 calibrated S0 + 9-task OpenFE slice | 8 S0 + 9 RBFE | 4.44 | 1.4025 GPU-h (S0) + 3.0328 GPU-h (slice) |
| `hsp90_kung` Stage-2 campaign (`132209` -> `132210` -> `132211`) | 0 of 261 (`PENDING`) | 0.00 (queued) | 11 prep (`0-10%8`) -> 55 S0 (`0-54%8`) -> 195 RBFE (`0-194%10`); 22 windows on 2 ring-breaking edges |

## Claimcheck grading and provenance status

Experiments `csbrt_workflow_adoption`, `hsp90_3rlp_openfe` (`14 of 14` quotable), `hsp90_3rlp_input_audit` (`19 of 19` quotable; `14` claims: `12` `agrees`, `2` `unverifiable`), `hsp90_3rlp_file_forensics` (`15 of 15` quotable; `15` claims: `11` `agrees`, `3` `refuted`, `1` `unverifiable`), `hsp90_3rlp_pymol_visuals` (`16 of 16` quotable; `7` claims: `7` `agrees`), `hsp90_3rlp_single_target`, `ev71_seeded_replicates`, `ev71_gci_titration_pilot`, `gci_regime_diagnostic`, `gci_hyperparam_calibration` (`12 of 12` quotable; `18` claims: `9` `agrees`, `3` `refuted`, `6` `unverifiable`), `water_regime_atlas`, `gcmc_ab`, `gcmc_placement_f1`, `gcmc_md_classification`, `gcmc_literature_and_manifests` (`15 of 15` quotable; `11` of `11` `agrees` across `23` reconciled checksum manifests), `gcmc_fep_paper_atoms` (`18 of 18` quotable, `34` atoms), `gcmc_fep_paper` (`52 of 52` quotable, `28` cited references, `0` `long_sentence` warnings), and `gcmc_fep_deck` (`48 of 48` quotable, `15` slides) pass `python -m claimcheck.grading` with `EXECUTED` status and `results/graph.ttl` present. In `/home/ben/code/shared/ledger/MASTER_LEDGER_experiments.tsv`, `csbrt-gcmc-fep` holds `61` declared experiments (`50` adjudicated, `509` claims: `304` `agrees`, `99` `refuted`, `106` `unverifiable`), while `/home/ben/code/shared/data/USING.tsv` links all five `protonation_variants/*` holdings (`19` usable of `36` entries, `0` orphan blocks). Five items carry partial grading outputs or pending execution:

- `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_fep_scatter` reports `10 of 12` quotable (`EXECUTED: 11`, `NONE: 1`).
- `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_standard_accuracy` reports `6 of 9` quotable (`EXECUTED: 6`, `NONE: 3` for `results/dashboard.html`, `results/proposals.json`, `results/proposals.md`).
- `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/corpus/ev71_gcmc_consistency` reports `10 of 13` quotable (`20` adjudicated claims; `results/dashboard.html`, `results/proposals.json`, `results/proposals.md` at `NONE`).
- `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/protonation_variant_spread` reports `7 of 10` quotable (`9` adjudicated claims; `results/dashboard.html`, `results/proposals.json`, `results/proposals.md` at `NONE`).
- `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/corpus/gcmc_literature_and_manifests/context.pending.toml` holds 10 pre-registered pending campaign claims (`CC01` through `CC10`).
