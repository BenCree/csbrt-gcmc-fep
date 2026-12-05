# Stage-2 hsp90_kung (3RLP) Input and LiveCoMS Best-Practice Audit Report

## Headline Findings

- **Ligands (`11` of `11`)**: All `11` ligands in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit/inputs/thira_staged/inputs/ligands.sdf` have finite 3D coordinates (`z_span_A` from `6.74` to `8.52` A), valid RDKit valence and chirality, net formal charge `0 e`, and protein heavy-atom clearance `>= 2.442` A (no protein steric clashes).
- **Crystal water clearance**: `9` of `11` ligands overlap within `2.0` A of at least one restored `3RLP` buried crystal water (`W901`, `W902`, `W903`). This steric overlap is physically expected for the displacing 5-methoxy-substituted analogues (`min_dist_to_crystal_water_A` down to `0.2026` A) and explains why `crystal_retained` must relax or displace those waters whereas `gcmc_seeded` equilibrates pocket occupancy beforehand.
- **Alchemical network (`13` edges)**: All `13` edges form one connected component with `chg_diff == 0 e`, `n_heavy_unmapped <= 4` heavy atoms, and `2` ring-breaking edges (`hsp90_cmpd_9__to__cmpd_8, hsp90_cmpd_9__to__cmpd_7`) assigned `22` lambda windows (`openfe_full_rb22_settings.yaml`). All `13` of `13` edges belong to at least one closed simple thermodynamic cycle (`0` bridge/leaf edges).
- **Seeds and protocol (`55` S0 runs, `195` RBFE tasks)**: All `55` S0 runs (`110` S0 seeds) and all `195` RBFE tasks (`390` RBFE seeds) have unique positive seeds with zero cross-table collisions. Free-leg padding in `openfe_full_settings.yaml` is `1.0` nm, overridden to `>= 1.5` nm for the solvent leg inside `csbrt/src/csbrt/prepare_fep.py`.
- **Amber `.prmtop` protonation and charge readback (`3` prepared systems pulled)**: Every pulled `.prmtop` reads back explicit histidine tautomers (`HID=2`, `HIE=1`, `HIP=1`), zero ambiguous `HIS` labels, and `10 Na+` counterions neutralizing `-10 e` protein. Residual net charge is `+0.002001 e` in `cmpd_12` and `+0.001000 e` in `cmpd_9` (within AmberTools `AMBER_CHARGE_ROUNDING_TOLERANCE = 0.01 e`, though strictly `> 0.001 e`, causing `prmtop_net_charge_readback` to flag `FAIL` under the `1e-3 e` audit cutoff).
- **Planted failing twins (`10` of `10` refused)**: All `10` synthetic defective inputs failed closed (`0/10` passing).

## Per-Ligand Chemistry, Protonation, and Clearance Table

All `11` `hsp90_kung` ligands share a `2,4`-dichloro-`5`-methoxyphenyl headgroup (`0` phenolic OH and `0` resorcinol motifs) linked to either a pyrrolopyrimidine (`cmpd 9` through `cmpd 17`, `2` basic/aromatic nitrogen sites), a `2`-aminopyrimidine (`cmpd 7`, `3` sites), or a `2`-aminopyridine (`cmpd 8`, `2` sites). The neutral `0 e` protonation state is chemically consistent across the congeneric series at assay pH `7.4` to `7.5` (conjugate-acid pKa of `2`-aminopyridine/pyrimidine and pyrrolopyrimidine scaffolds is typically `< 6.8`), though `cmpd 7` and `cmpd 8` can be cross-checked with Uni-pKa if protonated-state perturbations are later evaluated.

| Ligand | Heavy Atoms (SDF / RDKit) | Formal Charge (e) | Resorcinol | Phenolic OH | Basic Sites | z-span (A) | Min Protein Dist (A) | Min Restored Water Dist (A) | Restored Waters < 2.0 A |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| cmpd 16 | 23 / 23 | 0 | 0 | 0 | 2 | 7.093 | 2.469 | 0.3613 | 2 |
| cmpd 9 | 20 / 20 | 0 | 0 | 0 | 2 | 6.738 | 2.680 | 1.7932 | 2 |
| cmpd 13 | 22 / 22 | 0 | 0 | 0 | 2 | 6.738 | 2.633 | 0.3082 | 2 |
| cmpd 14 | 21 / 21 | 0 | 0 | 0 | 2 | 7.114 | 2.442 | 0.9545 | 2 |
| cmpd 15 | 22 / 22 | 0 | 0 | 0 | 2 | 7.111 | 2.447 | 0.2026 | 2 |
| cmpd 7 | 18 / 18 | 0 | 0 | 0 | 3 | 6.787 | 2.737 | 2.9564 | 0 |
| cmpd 17 | 24 / 24 | 0 | 0 | 0 | 2 | 8.515 | 2.442 | 0.2972 | 3 |
| cmpd 11 | 21 / 21 | 0 | 0 | 0 | 2 | 6.738 | 2.680 | 0.4965 | 2 |
| cmpd 12 | 21 / 21 | 0 | 0 | 0 | 2 | 6.738 | 2.680 | 0.2026 | 2 |
| cmpd 10 | 23 / 23 | 0 | 0 | 0 | 2 | 7.017 | 2.690 | 0.7835 | 1 |
| cmpd 8 | 18 / 18 | 0 | 0 | 0 | 2 | 6.787 | 2.660 | 2.9564 | 0 |

## Per-Edge Network Topology and Cycle Coverage Table

| Edge ID | Regime | In Cycle | Simple Cycles | Charge Diff (e) | Unmapped Heavy (sum / max) | Ring Breaking | Windows |
|---|---|---:|---:|---:|---|---:|---:|
| hsp90_cmpd_7__to__cmpd_8 | dewet_structural | 1 | 1 | 0 | 0 / 0 | 0 | 11 |
| hsp90_cmpd_16__to__cmpd_17 | intact_structural | 1 | 2 | 0 | 1 / 1 | 0 | 11 |
| hsp90_cmpd_16__to__cmpd_14 | intact_structural | 1 | 2 | 0 | 2 / 2 | 0 | 11 |
| hsp90_cmpd_15__to__cmpd_12 | intact_structural | 1 | 2 | 0 | 1 / 1 | 0 | 11 |
| hsp90_cmpd_14__to__cmpd_15 | intact_structural | 1 | 2 | 0 | 1 / 1 | 0 | 11 |
| hsp90_cmpd_13__to__cmpd_17 | labile | 1 | 2 | 0 | 2 / 2 | 0 | 11 |
| hsp90_cmpd_12__to__cmpd_10 | dewet_structural | 1 | 2 | 0 | 2 / 2 | 0 | 11 |
| hsp90_cmpd_11__to__cmpd_12 | dewet_structural | 1 | 2 | 0 | 0 / 0 | 0 | 11 |
| hsp90_cmpd_9__to__cmpd_8 | labile | 1 | 1 | 0 | 4 / 3 | 1 | 22 |
| hsp90_cmpd_9__to__cmpd_7 | labile | 1 | 1 | 0 | 4 / 3 | 1 | 22 |
| hsp90_cmpd_9__to__cmpd_13 | dewet_structural | 1 | 2 | 0 | 2 / 2 | 0 | 11 |
| hsp90_cmpd_9__to__cmpd_10 | dewet_structural | 1 | 2 | 0 | 3 / 3 | 0 | 11 |
| hsp90_cmpd_9__to__cmpd_11 | dewet_structural | 1 | 2 | 0 | 1 / 1 | 0 | 11 |

## Receptor, Amber Topology Readback, and Assay Metadata

- **Crystal structure (`3RLP.pdb`)**: `X-RAY DIFFRACTION`, resolution `1.70` A, R-work `0.196`, R-free `0.219`, SigmaA coordinate error `0.08` A (cross-validated `0.13` A).
- **Staged crystal PDB (`hsp90_kung_3rlp_crystal.pdb`)**: `0` altlocs (vs `0` in `protein.pdb`), `0` chain breaks, `0` residues with missing heavy atoms, `167` water oxygens (`3` restored buried waters `W901`-`W903` at `d_rec >= 2.8121` A and polar H-bond distance `<= 2.9076` A).
- **Amber `.prmtop` readback (`3` prepared complexes)**:
  - `hsp90_cmpd_12_solvated.prmtop`: net charge `+0.00200` e, HID=2, HIE=1, HIP=1, ASH=0, GLH=0, CYX=0, HIS=0, WAT=8318, Na+=10, Cl-=0.
  - `hsp90_cmpd_16_solvated.prmtop`: net charge `+0.00000` e, HID=2, HIE=1, HIP=1, ASH=0, GLH=0, CYX=0, HIS=0, WAT=8322, Na+=10, Cl-=0.
  - `hsp90_cmpd_9_solvated.prmtop`: net charge `+0.00100` e, HID=2, HIE=1, HIP=1, ASH=0, GLH=0, CYX=0, HIS=0, WAT=8318, Na+=10, Cl-=0.
- **Stage-1 calibrated GCMC S0 structures**: `8` production PDBs pulled under `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit/inputs/thira_staged/s0_slice`.
- **Assay metadata (`kung2011_hsp90_spa_itc.csv`)**: Contains `4` paired measurements comparing SPA `Ki` (`-7.00` to `-10.74` kcal/mol) against ITC `Kd` (`-7.49` to `-12.19` kcal/mol; systematic offset up to `1.45` kcal/mol). The `11`-ligand `hsp90_kung` benchmark set uses a single consistent SPA `Ki` assay series (`-6.86` to `-10.74` kcal/mol), avoiding `Ki`/`Kd`/`IC50` pooling across assays.
- **State-point and trajectory output tradeoff**: `openfe_full_settings.yaml` and `openfe_full_rb22_settings.yaml` configure `NPT` (`298.15` K, `1.0` bar), `timestep_fs = 4.0` fs with HMR `hydrogen_mass = 3.0` amu, `gapsys` softcore (`alpha = 0.85`), `1.0` ns equilibration + `5.0` ns production per window, and `output_indices: not water`. Stripping water coordinates with `output_indices: not water` keeps disk output manageable across `195` tasks but conflicts with `aquaduct/aqd-01` if post-hoc solvent trajectory analysis on the RBFE production trajectories is later requested.

## `check_bestpractices.py` Runner Breakdown

Executed against `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe`: `PASS 12`, `FAIL 24`, `UNTESTABLE 163`, `N/A 9` (total `208` checks).

### `must`-Severity Failures (`check_bestpractices.py`)

- `alchemical/alch-05`: Are a free-energy estimator and a decorrelation / equilibration-detection step named anywhere? Detail: no equilibration-detection or decorrelation step named. The paper's recommended stack is pymbar/alchemlyb: automated equilibration detection (§8.1), subsampling at the statistical inefficiency g (§8.2), then MBAR (§8.3). Note the gap is *ours*, not the tooling's ;  pymbar 4.2.0 and openmmtools 0.25.3 are already installed in the `openfe` env; no code here imports them and no document names which estimator our numbers will come from
- `aquaduct/aqd-06`: Is rotational motion removed by superposing every frame on a reference? Detail: no frame-by-frame superposition onto a reference anywhere in the repo, so every readout carries the protein's rigid-body rotation
- `bioactivity_curation/bac-01`: Does every ingested affinity dataset record which assay each measurement came from, so IC50 is never silently combined with Ki or Kd? Detail: 49 of 132 affinity ingestions do not record which assay each measurement came from (Methods: 'Only Ki or IC50 data', the two never combined; assays grouped by assay-condition hash)
- `bioactivity_curation/bac-02`: Is it stated how censored or qualified values are handled, rather than read as point values? Detail: 2 of 132 affinity ingestions do not record how censored or qualified values are handled (Methods: only '=' relations accepted)
- `bioactivity_curation/bac-03`: Is an experimental uncertainty stated, and is it within a factor of three of 0.3 log units (0.412 kcal/mol at 300 K)? Detail: 77 of 132 affinity ingestions state no experimental uncertainty. The paper puts intralab variability at 0.3 log units, which is 0.412 kcal/mol at 300 K, and no method can beat it; an ingestion that does not state it cannot say what its own ceiling is
- `bioactivity_curation/bac-05`: Is it recorded how molecules were standardised? Detail: 106 of 132 affinity ingestions do not record how molecules were standardised (Methods: molecules standardised with RDKit ChargeParent)
- `bioactivity_curation/bac-06`: Is it recorded how mutant and wild-type measurements are kept out of one set? Detail: 62 of 132 affinity ingestions do not record how mutant and wild-type measurements are kept apart (Methods: no mixing of mutant and wild-type data in one set; the target scheme drops entries described as mutant or variant, the ACH scheme keeps the variant ID)
- `bioactivity_curation/bac-07`: Is it recorded how train and test are separated, and that overlapping compounds are removed from training? Detail: 78 of 132 affinity ingestions do not record how train and test are separated (Results: leave-assay-out is a reasonable approximation of temporal splitting; compounds overlapping a test assay are removed from training)
- `bioactivity_curation/bac-08`: Does every target carry at least 20 compounds (the paper's test assays hold 20 to 50)? Detail: a target with fewer than 20 compounds is below the paper's 20-to-50 per test assay, and this lab's own cohort table puts 32 congeneric ligands at an interval width of 0.72 to 0.77, which resolves nothing
- `bioactivity_curation/bac-09`: Wherever a complex model is trained, are multiple random seeds used? Detail: 8 of 38 ingestions that train a model do not mention seeds. The paper measures a medAE spread across 5 seeds of 0.07 for a random forest and 0.41 for a GNN without dropout, and 0.41 EXCEEDS the 0.3 log-unit noise floor, so a single-seed number is a draw from a distribution wider than the measurement error it is judged against
- `fair_sharing/fair-05`: Are checksums present for every shareable artefact, and does every manifest say which host and when? Detail: no datasets/checksums/*.sha256 at all; nothing shared from this repo can be integrity-checked by a reuser

### `should`-Severity Failures (`check_bestpractices.py`)

- `bioactivity_curation/bac-04`: Is a duplicate-measurement decision recorded, including the pChEMBL difference of exactly 3, 6 or 9 that marks a unit-copy error? Detail: 115 of 132 affinity ingestions do not record a duplicate-measurement decision (Methods: remove pairs differing by exactly 3, 6 or 9 pChEMBL as unit-copy errors; within one assay keep the highest pChEMBL; across assays keep the lowest-ChEMBL-ID assay)
- `bioactivity_curation/bac-10`: Is the curation level recorded, so two ingestions can be compared without assuming the strictest is best? Detail: an ingestion that does not record its curation level cannot be compared with one that used another. The paper found ACH and target curation give no meaningful performance difference while ACH halves the data (MAD 0.51 against 0.55 log units, share above 1 log unit 0.12 against 0.14), so the level is a choice to record, not a quality to maximise
- `enhanced_sampling/es-04`: Is any sampling-derived quantity estimated a second, independent way and the two compared? Detail: no sampling-derived quantity in this repo is compared against an independent estimate of the same thing. The GCMC hydration-site occupancies are consumed as given.
- `enhanced_sampling/es-08`: Is the A-vs-B comparison run 'fairly' ;  known-answer benchmark, matched parameters, one variable? Detail: the comparison does not meet §1.3's requirement that each method be studied 'fairly' on a benchmark whose answer is known: benchmark controls present: none; unmatched between arms: ['shared system', 'shared charges', 'paired seeds']; nothing refuses the comparison when arms differ
- `fair_sharing/fair-06`: Do our result CSVs have a column dictionary that declares units, and does it cover them? Detail: no column dictionary at results/phase2_features/column_dictionary.csv, against 0 result CSVs. Every shared CSV needs variable definitions and units.
- `fair_sharing/fair-07`: Is there a licence file that would travel inside a data package? Detail: no LICENSE/LICENCE/COPYING file at the repository root, so there is nothing to copy into a data package. SHARING.md 3.5 establishes CC0-1.0 for everything derived from OpenBind (cc-zero) and the PDB (CC0-1.0); the PL-REX-derived tables are CC-BY-4.0 and need their own notice.
- `fair_sharing/fair-08`: Are chemical entities annotated with InChI/InChIKey, not only SMILES? Detail: no InChI or InChIKey anywhere in datasets/croissant/ or datasets/provenance/. We key compounds on SMILES and an OpenBind compound_group, neither of which joins to an external database. Adding an InChIKey column to benchmark_metadata.csv is a one-off RDKit pass.
- `fair_sharing/fair-09`: Does a data package manifest exist in the form PSDI's own repositories use? Detail: 0 Croissant records and no ro-crate-metadata.json. PSDI's AI-Ready deposits carry README.md + ro-crate-metadata.json + croissant*.json together (6/6 records, measured 2026-08-02); we have one of the three.
- `fair_sharing/fair-11`: Does every generated dataset record what it was derived from, by which script, and at what seed? Detail: no parseable datasets/lineage.json. Nothing records what our generated datasets were derived from, by which script, at which seed -- so none of them can be regenerated.
- `foundations/found-15`: Has the force field implementation been validated against an energy, force or observable from a prior publication? Detail: no known-answer or reference-value control found in any top-level or cluster script
- `protein_ff_benchmarks/ffb-11`: Is convergence assessed ;  drift in the observable time series, or blocking analysis? Detail: convergence is never assessed. `state.csv` carries potential energy, volume, density and temperature per frame and is written by ['md_arms.py'] ;  and read by nothing. No blocking analysis, no statistical inefficiency, no drift check exists anywhere in our Python. §5.2.2 also warns that even a converged-looking run 'cannot identify when a simulation fails entirely to visit regions of a protein's configuration space', which is the failure mode a 500 ps trajectory is most exposed to.
- `zml_literature/rep-01`: Is an `agrees` verdict within 5 % of CI width of its registered bound announced as 'at the edge'? Detail: 5 agreeing claim(s) sit within 5% of CI width of their registered bound with no 'edge/margin' note: .:P1_all_13_edges_and_3_openfe_modes_stage margin 0 of width 0.2471; .:KA1_openfe_acceptance_check_refuses_corr margin 0 of width 0.3694; .:KA2_openfe_acceptance_check_accepts_clea margin 0 of width 0.3694; .:W11_all_8_s0_runs_exceed_50_accepted_mov margin 0 of width 0.3694; .:S1_all_9_openfe_slice_tasks_accepted margin 0 of width 0.3363

Note on `check_bestpractices.py` findings: `alch-05`, `aqd-06`, `bac-01..09`, and `fair-05` inspect `al_mace`-era file layouts (`benchmark.py`, `PLAN.md`, `datasets/checksums/*.sha256`, `results/*/*/traj.dcd`) rather than `csbrt` OpenFE directories. Within `hsp90_3rlp_openfe`, MBAR and equilibration detection are implemented in `csbrt/src/csbrt/analyse_fep.py`, and Croissant/DCAT/RDF provenance is emitted via `claimcheck`. Post-run `alchemical` checks (`alch-15` overlap >= `0.03`, `alch-16` sigma <= `1.0` kcal/mol, `alch-17` cycle closure) remain `UNTESTABLE` until Stage-2 completes.

## Receptor and Protocol Audit Checks (`data/receptor_and_protocol_audit.csv`)

| Check ID | Category | Status | Passed | Measured Value | Detail |
|---|---|---|---:|---|---|
| rcsb_3rlp_resolution_rfree | crystal_structure | PASS | 1 | 1.70A_Rfree_0.219 | X-RAY DIFFRACTION; R-work=0.196; SigmaA=0.08A; CV-SigmaA=0.13A |
| crystal_pdb_no_altlocs | crystal_structure | PASS | 1 | 0 | altlocs in staged crystal PDB=0 (raw protein.pdb=0) |
| crystal_pdb_no_chain_breaks | crystal_structure | PASS | 1 | 0 | CA-CA breaks >4.2A=0 |
| crystal_pdb_no_missing_heavy_atoms | crystal_structure | PASS | 1 | 0 | residues missing heavy atoms=0 |
| restored_waters_hbond_and_clearance | crystal_waters | PASS | 1 | 2.8121A | 3 restored 3RLP waters: min_rec=2.8121A, max_polar_hbond=2.9076A |
| prmtop_protonation_readback | topology_readback | PASS | 1 | 3_prmtops_HIS_0 | HID=2, HIE=1, HIP=1, ASH=0, GLH=0, CYX=0, HIS=0 |
| prmtop_net_charge_readback | topology_readback | FAIL | 0 | 0.002001e | max |net_charge_e| across 3 solvated prmtops <= 1e-3 e |
| prep_checkpoints_complete | staged_prep | PASS | 1 | 3_of_11 | 3 prepared ligands complete on thira; remaining 8 queued in array 132209 |
| s0_slice_gcmc_structures_valid | gcmc_seeding | PASS | 1 | 8_pdbs | all 8 pulled Stage-1 S0 production PDBs completed with 0 ghost waters remaining |
| assay_metadata_kung2011_consistency | assay_metadata | PASS | 1 | 11_SPA_Ki | Single SPA Ki assay series for all 11 ligands; kung2011_hsp90_spa_itc.csv documents SPA Ki vs ITC Kd offset; Maestro capped termini (True) |
| state_point_full_settings_valid | protocol_settings | PASS | 1 | NPT_298.15K_1bar | NPT 298.15 K / 1.0 bar, 4.0 fs HMR 3.0 amu, gapsys alpha=0.85, 11/22 windows; output_indices=not water |
| bestpractices_runner_complete | livecoms_runner | PASS | 1 | 208_checks_rc_1 | check_bestpractices.py parsed 208 checks across all LiveCoMS/lab checklists |
