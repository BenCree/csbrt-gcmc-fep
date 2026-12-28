# Estimator Parity across Thirteen 22-Window HSP90 Tasks (MBAR, BAR, Soft-Core TI)

Adjacent two-state BAR and 22-window soft-core thermodynamic integration agree linearly with MBAR across all thirteen tasks.
System: HSP90 N-terminal domain (PDB 3RLP, hsp90_kung benchmark). Cohort: 13 tasks across 5 plotted ligands (cmpd 10, cmpd 12, cmpd 13, cmpd 16, cmpd 17).
Mark definitions: each point is one completed 22-window bound-minus-free relative binding free-energy task; coral circles compare adjacent BAR against MBAR; steel-blue triangles compare trapezoidal soft-core TI against MBAR; horizontal and vertical error bars show +/- 1 propagated leg standard error in kcal/mol; the dashed charcoal line marks exact identity (y = x). Companion 2D chemical structures sit in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe_22win_spo_ti_completion/figures/openfe_22win_ligands_structures.png`.

| Task | Transformation | Water protocol | Replicate | MBAR ddG +/- SE (kcal/mol) | BAR ddG +/- SE (kcal/mol) | Soft-core TI ddG +/- SE (kcal/mol) |
|---:|---|---|---:|---:|---:|---:|
| 0 | hsp90_cmpd_16__to__cmpd_17 | gcmc_seeded | 1 | 3.683 +/- 0.145 | 3.688 +/- 0.017 | 3.905 +/- 0.026 |
| 1 | hsp90_cmpd_16__to__cmpd_17 | gcmc_seeded | 2 | -0.881 +/- 0.090 | -0.834 +/- 0.015 | -0.739 +/- 0.022 |
| 2 | hsp90_cmpd_16__to__cmpd_17 | gcmc_seeded | 3 | -0.783 +/- 0.089 | -0.856 +/- 0.015 | -0.761 +/- 0.022 |
| 3 | hsp90_cmpd_16__to__cmpd_17 | gcmc_seeded | 4 | 3.654 +/- 0.159 | 3.658 +/- 0.017 | 3.862 +/- 0.026 |
| 4 | hsp90_cmpd_16__to__cmpd_17 | gcmc_seeded | 5 | -0.820 +/- 0.091 | -0.799 +/- 0.015 | -0.697 +/- 0.023 |
| 5 | hsp90_cmpd_12__to__cmpd_10 | crystal_retained | 1 | 1.657 +/- 0.374 | 1.746 +/- 0.029 | 1.807 +/- 0.041 |
| 6 | hsp90_cmpd_12__to__cmpd_10 | crystal_retained | 4 | 1.486 +/- 0.360 | 1.521 +/- 0.029 | 1.567 +/- 0.041 |
| 7 | hsp90_cmpd_13__to__cmpd_17 | crystal_retained | 1 | 5.143 +/- 0.177 | 5.143 +/- 0.026 | 5.489 +/- 0.038 |
| 8 | hsp90_cmpd_13__to__cmpd_17 | crystal_retained | 2 | 5.837 +/- 0.237 | 5.849 +/- 0.027 | 6.258 +/- 0.039 |
| 9 | hsp90_cmpd_13__to__cmpd_17 | crystal_retained | 3 | 6.385 +/- 0.283 | 6.450 +/- 0.028 | 6.897 +/- 0.041 |
| 10 | hsp90_cmpd_13__to__cmpd_17 | crystal_retained | 4 | 7.429 +/- 0.297 | 7.465 +/- 0.028 | 7.951 +/- 0.040 |
| 11 | hsp90_cmpd_13__to__cmpd_17 | crystal_retained | 5 | 5.328 +/- 0.183 | 5.385 +/- 0.026 | 5.757 +/- 0.038 |
| 12 | hsp90_cmpd_13__to__cmpd_17 | crystal_retained | 6 | 6.889 +/- 0.252 | 6.757 +/- 0.027 | 7.204 +/- 0.040 |
