# Literature and data search: control data and a second target (2026-12-01)

Read-only search. Nothing was computed or run. Counts below come from `grep -c` and `ls` on local files; every other number was read on the page named. "Read" means I read the page or PDF text; "snippet" means a search result only.

## 1. Public control data (RBFE without GCMC)

| set | local path | engine / force field | ligands | licence | GCMC? | source read |
|---|---|---|---|---|---|---|
| OpenFE 2024 Industry Benchmarks, public sets (JACS 8 systems, Merck 8, water set 8, others) | /home/ben/code/shared/data/benchmarks/IndustryBenchmarks2024 (inputs: industry_benchmarks/input_structures/prepared_structures; results: industry_benchmarks/analysis/processed_results/combined_pymbar3_edge_data.csv, per-edge, 3 repeats, plus combined_pymbar3_calculated_dg_data.csv) | OpenMM 8.1.1, Amber14SB, TIP3P, OpenFF Sage 2.2.0, AM1-BCC, 11 lambda x 5 ns, 3 repeats (read: https://pmc.ncbi.nlm.nih.gov/articles/PMC13555741/) | water_set 8 systems, 76 ligand rows in calculated_dg csv (grep) | repo MIT (read: https://zenodo.org/records/17245550); licence of the raw Zenodo results records not confirmed | No. The paper says enhanced water sampling "is not currently available in the OpenFE protocol" | paper read; local files read |
| Schrodinger public benchmark (FEP+ 21-4) | /home/ben/code/shared/data/benchmarks/public_binding_free_energy_benchmark (21_4_results/edge_predictions, ligand_predictions) | FEP+, which uses GCMC in the complex leg (Hui and de Groot state the FEP+ values "correspond to runs that employed GCMC") | water set: 8 systems | MIT | Yes, so this is the WITH-GCMC reference, not a control | local README read; Hui paper text read |
| OpenFF protein-ligand-benchmark (Hahn et al.) | /home/ben/code/shared/data/fepbench/plbenchmark | inputs only, no results in this repo | thrombin 23, mcl1 25, p38 29, ptp1b 22, hif2a 37 (top-level keys in ligands.yml) | code MIT, data CC-BY-4.0 (LICENSE_DATA, local) | n/a | local files |
| openfe-benchmarks (github.com/OpenFreeEnergy/openfe-benchmarks) | not local | OpenFE submissions with `computational_results.json.bz2` per submission | jacs_set and others | MIT | No | page read: https://github.com/OpenFreeEnergy/openfe-benchmarks |
| OpenFF 2.2.1 / 2.3.0rc RBFE on JACS set | not local | OpenFE, three charge variants | JACS set | not read | No | snippet only: https://zenodo.org/records/17402622 |
| SOMD2 benchmark on a public set | none found | none found | none found | none found | none found | searched; loch and somd2 READMEs give no RBFE validation. loch validation is bulk water and BPTI only (https://raw.githubusercontent.com/OpenBioSim/loch/main/WHITEPAPER.md, read) |

**Same-series control already local.** /home/ben/code/shared/data/rowan_openbind_ev_a71_rbfe/openbind_ev71_2a_pyrrolidine_benchmark_release/results/ holds per-edge and per-compound Rowan RBFE results on the 32-compound pyrrolidine subset. The README calls them "a baseline and not yet good". Engine and water treatment not read; check before use.

**Confounding caveat, per control.**
- OpenFE (OpenMM, Sage 2.2.0, Amber14SB): differs from SOMD2 in engine, ligand force field and protocol. A SOMD2 run without GCMC on the same public inputs (prepared PDB plus ligands.sdf plus edges in the graphml) is possible and is the only clean control. OpenFE numbers alone confound GCMC with engine.
- FEP+ 21-4: closed engine, cannot be reproduced with SOMD2, and it includes GCMC. Use only as a published ceiling.
- Hui and de Groot (GrandFEP, GAFF2, OpenMM) also differ in force field, so their GCMC versus OpenFE gap of 0.92 versus 1.60 kcal/mol (read, PMC13374029 and the saved PDF, J. Chem. Theory Comput. 22, 6709, 2026, CC BY) confounds GCMC with engine, force field and sampling budget.

## 2. Benchmark target criteria (Hahn et al., LiveCoMS 4(1):1497, 2022)

Source read as text: https://livecomsjournal.org/index.php/livecoms/article/download/v4i1e1497/1399/5059 (checklist "Minimal and ideal requirements for a dataset"). Quoted:
- "Experimental structure should be Iridium classified as at least MT (ideally HT)."
- "Single source experimental activities (ideally from a biophysical assay)."
- "At least 16 (ideally 25) data points/ligands."
- "A dynamic range of at least > 3.0 kcal mol-1 ... (ideally > 5 kcal mol-1)."
- Structure checklist: DPI or coordinate error < 0.7; Rfree < 0.45 at resolution <= 3.5 A; R minus Rfree <= 0.05; no crystal packing atoms within 6 A of any ligand atom; ligand RSCC > 0.90; ligand and active-site occupancy > 0.80; "Confirm active site crystallographic waters have density and no difference density".
- The guide itself says the ideal is hard to meet and recommends annotating sets by these criteria.

Checked against local data (not against the PDB itself):
- Thrombin, PDB 2ZFF: DPI 0.15, Iridium HT, score 0.3, 23 ligands, comment "expulsion of a single water molecule from the active site" (/home/ben/code/shared/data/fepbench/plbenchmark/data/thrombin/00_data/target.yml). Meets minimal and ideal ligand count.
- Water set dynamic ranges (/home/ben/code/shared/data/benchmarks/public_binding_free_energy_benchmark/fep_benchmark_inputs/structure_inputs/waterset/subset_metadata.csv): urokinase 2.2, scytalone dehydratase 6.2, BRD4 2.6, HSP90 Woodhead 4.6, thrombin 4.3, TAF1(2) 2.3, CHK1 4.6, HSP90 Kung 3.9. Below 3.0: urokinase, BRD4, TAF1(2).
- Ligands per water-set system (grep of ligands.sdf in IndustryBenchmarks2024 water_set): thrombin 21, CHK1 13, HSP90 Kung 11, BRD4 8, TAF1(2) 8, scytalone dehydratase 7, urokinase 4, HSP90 Woodhead 4. Only thrombin reaches 16.

## 3. Second target with buried or displaced water

Literature (what was read):
- Ross et al. 2020, JCTC, doi 10.1021/acs.jctc.0c00660: abstract read via Europe PMC. Full text and SI returned 403, so per-system with and without GCMC numbers NOT read.
- OpenFE paper (PMC13555741, read): Ross et al. "reported improvements from the use of GCMC in only two of the eight systems"; OpenFE edgewise RMSE versus FEP+ (NPT), kcal/mol: HSP90 Woodhead 2.36 vs 2.44; HSP90 Kung 3.03 vs 4.21; urokinase 1.55 vs 0.68; thrombin 1.48 vs 1.24; Taf1 0.59 vs 0.67; Brd4 0.60 vs 2.23; scytalone dehydratase 2.35 vs 1.65; Chk1 1.39 vs 1.05. The paper warns the networks differ. Which "two systems" is not stated in the text I read.
- Ge et al. 2022, J Comput Aided Mol Des 36:767, doi 10.1007/s10822-022-00479-w: abstract read (Europe PMC). 21 protein-ligand systems, GCMC fails on five.
- Melling et al. 2023, JCTC 19:1050 (GCNCMC): search snippet and abstract only. Occluded water sites, three protein sites.
- Bruce Macdonald et al. 2018, JCTC 14:6586 (GCAP): snippet only. Scytalone dehydratase and A2A.
- Loch (https://github.com/OpenBioSim/loch, GPL-3.0, read): no RBFE validation published. SOMD2 supports `--gcmc` (https://github.com/OpenBioSim/somd2, read).
- No Loch or SOMD2 paper with RBFE with and without GCMC was found.

Candidate targets from the water set (inputs public, MIT, URL: https://github.com/OpenFreeEnergy/IndustryBenchmarks2024, also local):
- Thrombin (2ZFF): 21 to 23 ligands, Hahn-compliant. Weak GCMC discriminator: OpenFE 1.48 vs FEP+ 1.24, and Hui and de Groot say thrombin's difficulty is terminal phenyl rotation, not water.
- HSP90 Kung (3RLP): 11 ligands, range 3.9. Hui and de Groot show GCMC and water-swap rehydrate four conserved sites (Fig. 2 of the paper, read from PDF text).
- Scytalone dehydratase (3STD): 7 ligands, range 6.2, the Essex group's GCAP system.
- Per-system with and without GCMC numbers for these exist as figures in the GrandFEP repository (https://github.com/deGrootLab/GrandFEP, MIT, read) and the paper's SI (not read).

## 4. Ranked recommendation (the choice belongs to the project owner)

1. **Control set: the OpenFE water_set (8 systems, 76 ligand rows, per-edge results in local combined_pymbar3_edge_data.csv), re-run with SOMD2 without GCMC and then with.** Reason: public, MIT, inputs prepared, no GCMC in the published results, FEP+ with-GCMC results are published for the same inputs, and a SOMD2 pair on the same files removes the engine confound. The published OpenFE numbers alone cannot isolate GCMC.
2. **Second target: thrombin (2ZFF) from that set.** Reason: the only water-set system with at least 16 ligands, DPI 0.15 and Iridium HT, one displaced water, and a protease. Cost of the choice: the published gap with and without GCMC is small, so it may show no GCMC effect. If a positive control for GCMC is wanted, add HSP90 Kung (11 ligands, below the Hahn minimum) as a labelled exception.

Not done: Ross 2020 SI, Melling and Macdonald full text, the Zenodo licence for raw OpenFE results, PDB-level quality checks beyond what plbenchmark records.
