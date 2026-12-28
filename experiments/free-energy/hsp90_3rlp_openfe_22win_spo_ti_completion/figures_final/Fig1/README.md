# Fig1 | 22-Window OpenFE Overlap Rescue, TI/BAR/MBAR Parity, and Screened SPO-GCMC S0 Diagnostics on HSP90 (3RLP)

Deliverables: `Main.pdf` | `Main.svg` | `Main.png` | `FIGURE_LEGENDS.md` | `Extended_Data/` | `Source_Data/INDEX.csv`

## 1. Scientific Role & Core Claim
Upgrading OpenFE hybrid-topology replica exchange from 11 to 22 lambda windows lifts minimum adjacent overlap above 0.03 on 13 of 13 tasks (95% Clopper-Pearson CI [0.7529, 1.0000]) and increases overlap on cmpd 13 to cmpd 17 by +0.0368 (95% CI [0.0367, 0.0368], n = 6, two-sided exact sign-flip P = 0.03125).

## 2. Experimental / Analytical Setup & Sample Sizes
Target: HSP90 N-terminal ATP-binding domain (PDB 3RLP, hsp90_kung benchmark). Cohorts: n = 6 screened 6D SPO-GCMC S0 water-sampling runs (0.5 ns, B = -5.29, R = 10.0 A); n = 13 OpenFE 22-window HREX tasks (n = 26 bound and free legs, 5.0 ns production per window, gapsys soft-core alpha = 0.85).

## 3. Panel-by-Panel Key Numbers & Extended Data Map

| Panel | Task & Sample Size | Key Values vs Comparators | Takeaway |
|---|---|---|---|
| **a** | 11-win vs 22-win adjacent overlap (n = 13 tasks; n = 6 on cmpd 13 to cmpd 17) | All-task mean 0.0748 [0.0624, 0.0917]; cmpd 13 to cmpd 17 gain +0.0368 [0.0367, 0.0368] (P = 0.03125) | 22 windows eliminate the cmpd 12 to cmpd 10 NaN failure and double cmpd 13 to cmpd 17 overlap. |
| **b** | BAR and soft-core TI vs MBAR ddG parity (n = 13 tasks) | BAR Pearson r = 0.9998 [0.9996, 1.0000]; TI Pearson r = 0.9997 [0.9995, 0.9999] | All three free-energy estimators agree across the 22-window schedule. |
| **c** | Screened 6D SPO-GCMC S0 accepted moves (n = 6 replicates) | Mean 1112.8 [1061.7, 1156.7] moves per 0.5 ns (P = 0.03125 vs 50-move floor) | Screened orientational GCMC samples pocket hydration reproducibly across all six seeds. |
| **d** | Kinetic temperature stationarity (n = 6 S0 runs; n = 26 HREX legs) | S0 300.28 [300.16, 300.37] K; HREX legs 299.24 [299.14, 299.32] K | Both simulation cohorts hold stationary kinetic temperatures near their thermostat setpoints. |
| **e** | 2D ligand structures and cmpd 13 to cmpd 17 crystal_retained ddG (n = 6) | Replicate SD 0.897 [0.391, 1.115] kcal/mol; error vs exp +6.759 [6.111, 7.458] kcal/mol | Converged 22-window overlap isolates a reproducible trapped-water penalty when crystal waters are retained without GCMC. |

## 4. Claim Boundaries & Writing Guardrails
- Do not average relative binding free energies across protein targets; all results here apply strictly to HSP90 (3RLP).
- Overlap rescue proves alchemical estimator convergence, whereas resolving the trapped-water penalty on cmpd 13 to cmpd 17 requires GCMC water exchange.
- Claims C13_ddg_mbar_replicate_sd_N6_20261228 and C13_ddg_mbar_trapped_water_bias_N6_20261228 are dated additions registered on 2026-12-28.
