# OpenFE 2024 (no-GCMC) versus Schrodinger FEP+ 21-4 (active-GCMC) edge error by crystallographic water regime

Caption: Ross et al. water_set benchmark across 8 protein targets and 89 OpenFE perturbation edges. Each point is one perturbation edge comparing OpenFE 2024 (no-GCMC) absolute ddG error (x-axis, kcal/mol) against Schrodinger FEP+ 21-4 (active-GCMC) cycle-closed CCC absolute ddG error (y-axis, kcal/mol). Points below the dashed y = x reference line (0.6 pt) indicate lower edge error under active-GCMC FEP+ 21-4. Colour and marker denote the Decision 3 crystallographic water classification: vermilion circles for labile (sterically displaced buried water), orange squares for dewet_structural (conserved buried water stripped from input protein.pdb), blue triangles for intact_structural (conserved buried water retained in input protein.pdb), and grey diamonds for bulk_exposed. No individual edge error bars are drawn.

## Per-target edge regime counts and RMSE summary

| target | pdb_id | ca_rmsd_A | n_edges | labile | dewet_structural | intact_structural | bulk_exposed | openfe_dg_rmse_kcal | fepplus_dg_rmse_kcal |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| brd4 | 5I88 | 0.0027 | 8 | 0 | 0 | 8 | 0 | 0.651 | 0.980 |
| chk1 | 2E9V | 0.0062 | 15 | 5 | 10 | 0 | 0 | 1.014 | 0.945 |
| hsp90_kung | 3RLP | 0.0000 | 13 | 3 | 6 | 4 | 0 | 3.312 | 1.143 |
| hsp90_woodhead | 2XJJ | 0.1058 | 4 | 1 | 3 | 0 | 0 | 1.249 | 0.219 |
| scyt_dehyd | 3STD | 0.0000 | 7 | 0 | 0 | 7 | 0 | 1.794 | 1.198 |
| taf12 | 5I1Q | 0.0007 | 8 | 0 | 0 | 8 | 0 | 0.424 | 0.336 |
| thrombin | 2ZFF | 0.1300 | 30 | 4 | 26 | 0 | 0 | 1.069 | 0.723 |
| urokinase | 1GJ7 | 0.0000 | 4 | 0 | 0 | 4 | 0 | 0.812 | 0.320 |
