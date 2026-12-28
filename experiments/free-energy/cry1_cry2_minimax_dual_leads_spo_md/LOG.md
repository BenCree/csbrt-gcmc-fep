# Lab Book: `cry1_cry2_minimax_dual_leads_spo_md`

Registered 2026-12-27 before any topology, manifest, trajectory, receipt, or figure existed in this directory. **Pre-registered dual-isoform evaluation** scores CRY1 and CRY2 separately without cross-isoform averaging.

1. Question and Answer Criteria.
   - Do three unsimulated Pareto-shortlisted dual-isoform ligands (`ITBM_13188`, `ITBM_15966`, `ITBM_18453`) keep conserved pocket hydration and pose stability in CRY1 and CRY2?
   - Coupled 27.50 ns screened grand-canonical water sampling plus dynamics and 25.00 ns explicit-water dynamics test anchor water occupancy and ligand RMSD per receptor.
   - Quantum pocket cutouts (`MACE-POLAR-1M` in float64 and `UMA` `uma-s-1p2p1` in float32) measure wet interaction energies and three-body water bridging per receptor.

2. Exact Files, Rows, and Independent Units.
   - `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/staged_cohort_6.csv`: 6 solvated ligand-receptor complexes (3 CRY1 in `cry1_7dli`, 3 CRY2 in `cry2_7v8z`), unit `complex_id`.
   - `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/staged_all_tasks_14.csv`: 14 GPU tasks (2 quantum batches, 6 coupled 27.50 ns water-sampling runs, 6 explicit-water 25.00 ns runs), unit `task_id`.
   - `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/clean_receipt_fixtures_8.csv` and `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/corrupt_receipt_fixtures_8.csv`: 8 clean and 8 corrupt receipt fixtures, unit `fixture_id`.
   - Pending Stage-2 files under `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_minimax_dual_leads_spo_md/data/`: `all_gpu_runs_14.csv`, `qm_displaced_controls_16.csv`, `distance_ruler_validation_6.csv`, `cry1_minimax_summary_3.csv`, `cry2_minimax_summary_3.csv`, `cry1_combined_9.csv`, `cry2_combined_9.csv`, `cry1_qm_poses_4.csv`, and `cry2_qm_poses_4.csv`.

3. Method and Authorized Rule 6 Defaults.
   - Ligand charges use GAFF2 with AM1-BCC, protein residues use Amber ff14SB, and solvent uses TIP3P in a 10.0 A truncated octahedron with 0.15 M NaCl.
   - Stage-1 runs 1,500 minimization steps and 4.0 ps (2,000 steps) restrained NPT relaxation (`k_CA = 1000`, `k_lig = 500`, `k_wat_anchor = 2500` kJ/(mol*nm^2)) on OpenMM CPU (`OPENMM_CPU_THREADS=4`).
   - Rule 6 Default A (CRY2 receptor choice): we standardize all three dual leads on `cry1_7dli` and `cry2_7v8z` (`SHP656` holo pocket) rather than mixing `cry2_7ej9` for `ITBM_13188`.
   - Physical implication of Default A: `ITBM_13188` (`+1 e`, 23 heavy atoms) enters `cry2_7v8z` at 0.9875 cavity packing, testing `Trp417` lid breathing on one common receptor.
   - Rule 6 Default B (unrestrained production `k_CA = 0.0`): both 27.50 ns coupled water sampling and 25.00 ns explicit-water dynamics run without C-alpha restraints, permitting lid flexibility and pose drift.
   - Rule 6 Default C (emptied initial 10.0 A sphere in Workload A vs hydrated start in Workload B): Workload A tests unbiased water refilling (`gamma_wat = 1.0`, `cone_deg = 52.0`, `B = -5.288`, `6,875` cycles), while Workload B tests 25.00 ns kinetic water retention from `spo_hydrated`.
   - Rule 6 Default D (equilibration and decorrelation): Workload A applies Chodera `detect_equilibration` (`statistical inefficiency` `g`) before downstream `pymbar` / `MBAR` preparation, and Workload B discards the initial 5.00 ns (1,250 of 6,250 frames).
   - Rule 6 Default E (statistical power floor): each isoform holds 3 new dual leads (`2^3 = 8` sign patterns, `p_floor = 0.25 > 0.05`), so `N = 3` claims test the `unverifiable` power floor while isoform-specific pooling with the 6 archived leads reaches `N = 9` (`2^9 = 512`, `p_floor = 0.00391`).

4. Named Controls.
   - Crystal positive controls: `KL001` in `cry1_7dli` (CRY1) and `SHP656` in `cry2_7v8z` (CRY2) in the 8-pose quantum cutout batches.
   - Asymptotic zero-interaction control: 500.0 A vs 505.0 A supermolecular half-cell non-periodic displacement checks (`|E_disp| <= 0.05` kcal/mol).
   - Acceptance checker controls: 8 clean receipts vs 8 planted-corrupt receipts, plus a 14-task canonical zero-mean sign-flip random control.
   - Geometric alignment controls: atom-index-permuted ligand RMSD random baseline and known-displacement (2.0 to 4.5 A) non-superposing receptor-aligned RMSD ruler.

5. Units and Averaging.
   - Charges carry `e`, indicator flags and occupancies carry `1`, water counts carry `waters`, distances and RMSDs carry `A`, angles carry `deg`, energies carry `kcal/mol`, and compute cost carries `GPU-h`.
   - Every table and claim scores CRY1 and CRY2 separately without averaging across receptors.

6. Compute Cost.
   - Stage-1 CPU topology building and relaxation on `paros` costs 0.00 GPU-h (~2 min on 4 CPU threads).
   - Remote GPU execution budgets ~21.50 GPU-h total across Workload Q (2 single-core array tasks on `thira`), Workload A (`K = 6` packed on 1 `thira` GPU), and Workload B (`K = 6` packed on `lemnos` GB10).
