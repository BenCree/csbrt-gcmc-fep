# Minimum Adjacent Lambda Overlap across Thirteen 22-Window HSP90 Tasks

All thirteen 22-window replica-exchange tasks exceed the 0.03 minimum adjacent overlap floor across bound and free legs.
System: HSP90 N-terminal domain (PDB 3RLP, hsp90_kung benchmark). Cohort: 13 tasks (26 legs) across 3 ligand transformations.
Tasks 0 to 4 test cmpd 16 to cmpd 17 under screened 6D SPO-GCMC water seeding (replicates 1 to 5).
Tasks 5 and 6 test cmpd 12 to cmpd 10 with retained crystal waters (replicates 1 and 4; historical 11-window runs failed with NaN).
Tasks 7 to 12 test cmpd 13 to cmpd 17 with retained crystal waters (replicates 1 to 6).
Mark definitions: coral circles show 22-window bound-leg minimum adjacent Bhattacharyya/MBAR overlap; steel-blue squares show 22-window free-leg minimum adjacent overlap; open slate diamonds show historical 11-window minimum adjacent overlap where finite; the dashed charcoal line marks the 0.03 overlap floor. No error bars apply because each point is one finished leg overlap matrix minimum. Companion 2D chemical structures sit in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe_22win_spo_ti_completion/figures/openfe_22win_ligands_structures.png`.

| Task | Transformation | Water protocol | Replicate | Bound min overlap (1) | Free min overlap (1) | Historical 11-win min overlap (1) |
|---:|---|---|---:|---:|---:|---:|
| 0 | hsp90_cmpd_16__to__cmpd_17 | gcmc_seeded | 1 | 0.0710 | 0.0589 | 0.1450 |
| 1 | hsp90_cmpd_16__to__cmpd_17 | gcmc_seeded | 2 | 0.0591 | 0.0589 | 0.1450 |
| 2 | hsp90_cmpd_16__to__cmpd_17 | gcmc_seeded | 3 | 0.0591 | 0.0586 | 0.1450 |
| 3 | hsp90_cmpd_16__to__cmpd_17 | gcmc_seeded | 4 | 0.0709 | 0.0589 | 0.1450 |
| 4 | hsp90_cmpd_16__to__cmpd_17 | gcmc_seeded | 5 | 0.0589 | 0.0588 | 0.1450 |
| 5 | hsp90_cmpd_12__to__cmpd_10 | crystal_retained | 1 | 0.1347 | 0.1407 | NaN (11-win crash) |
| 6 | hsp90_cmpd_12__to__cmpd_10 | crystal_retained | 4 | 0.1353 | 0.1396 | NaN (11-win crash) |
| 7 | hsp90_cmpd_13__to__cmpd_17 | crystal_retained | 1 | 0.0739 | 0.0680 | 0.0313 |
| 8 | hsp90_cmpd_13__to__cmpd_17 | crystal_retained | 2 | 0.0740 | 0.0680 | 0.0313 |
| 9 | hsp90_cmpd_13__to__cmpd_17 | crystal_retained | 3 | 0.0760 | 0.0681 | 0.0313 |
| 10 | hsp90_cmpd_13__to__cmpd_17 | crystal_retained | 4 | 0.0755 | 0.0680 | 0.0313 |
| 11 | hsp90_cmpd_13__to__cmpd_17 | crystal_retained | 5 | 0.0748 | 0.0681 | 0.0313 |
| 12 | hsp90_cmpd_13__to__cmpd_17 | crystal_retained | 6 | 0.0752 | 0.0680 | 0.0313 |
