# Methods gathered for the EV-A71 2A GCMC + relative FEP campaign

Gathered 2026-12-01, read-only (this is the only file written). Nothing was computed except file hashes and counts read from run records.

Tags used on every value:

- REC = written by the run itself (run record, SOMD2 `config.yaml`, completion marker, log, `sacct`).
- CODE = read from a script. It is only a fact about a run if the script's sha256 matches the one in that run's record (checked where stated).
- LIB = library default, not recorded by the run. Always written with the version and the source file.
- NOT RECORDED = no source found.

Absolute paths are written out in full. Paths beginning `thira:` are on host `thira` (read with `ssh thira`). JSON keys are given where a line number does not exist.

**Read first (frame handling).** The FEP legs were built by three different versions of `prepare_fep.py`, and the two earlier versions have a documented free-leg placement problem. Evidence in this file: section 0.1 (hashes), section (e) (what each version did) and the failed-minimisation counts in section 5.1. Only S3, S4 and S5 have a per-leg merge with a placement check, and none of their markers carries a `frame_check` key (the later `verify_leg_frame` version, GitHub 7d23809, was not used by any run read). The runs behind the paper's scatter (S1) used the oldest version.

## 0. The series, and what separates them

The campaign system is the OpenBind EV-A71 2A protease pyrrolidine series: 32 ligands, 52 edges (REC: `thira:/home/moshe/cry/project_2/fep_manifest.tsv` has 52 edges; `thira:/home/moshe/cry/project_2/fep_manifest_51.tsv` has 51, it lacks `x7317a_to_x7427a`).

Do not merge these protocols. The tag on each value says which series it applies to.

| id | name | what it is | where |
|---|---|---|---|
| S0 | density series | endpoint MD with Loch GCMC, 32 ligands x 6 replicas = 192 runs | `thira:/home/moshe/cry/project_2/runs/ev71-density-series` |
| S1 | fep-runs-rep1..3 | SOMD2 FEP, no replica exchange, 11 windows, 1 ps energy sampling, bound leg GCMC off | `thira:/home/moshe/cry/project_2/runs/fep-runs-rep{1,2,3}` |
| S2 | rex-rep1..3 | as S1 plus replica exchange and randomised velocities, 10 ps energy sampling | `thira:/home/moshe/cry/project_2/runs/rex-rep{1,2,3}` |
| S3 | rex2-rep1..3 | as S2, different `prepare_fep.py` version | `thira:/home/moshe/cry/project_2/runs/rex2-rep{1,2,3}` |
| S4 | rex-lambda21-rep1..3 | as S3 with 21 windows, 8 edges only | `thira:/home/moshe/cry/project_2/runs/rex-lambda21-rep{1,2,3}` |
| S5 | GCMC A/B | SOMD2 FEP with Loch GCMC inside each bound-leg window (on) against GCMC off, 2.5 ns per window, plus 6 single-parameter arms | `thira:/work/ben/fep_ab/runs/*` |
| S6 | no-GCMC smoke | one ligand, smoke profile, plumbing test only | `thira:/work/ben/ev71_nogcmc` |
| S7 | GCI pilot | Adams-value titration of one 4 A sphere, one ligand, one replica | `/home/ben/code/projects/free-energy/experiments/ev71_gci_titration_pilot` |
| S8 | CRY1 AN139 to KL101 | one edge on a different protein (CRY1), no GCMC in FEP | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/aldo` |
| S9 | CRY1 7DLI prep | OpenFE MD preparation of CRY1 with Boltz-2 loop | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/protein_prep` |
| located, not read | `fep-runs-failed-0731` | 55-entry directory of the 2026-07-31 failed attempt | thira:/home/moshe/cry/project_2/fep-runs-failed-0731 |
| located, not read | `fep_ladder` | 96 FEP legs, all `gcmc: false` per the A/B comments; the A/B manifest is a symlink into it | thira:/work/ben/fep_ladder |

S8 and S9 are a different protein and are listed only in section 9. All paths below are written in full.

### 0.1 Which script version each series ran (the repo checkout is only one of them)

The checkout at `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/scripts` is the first GitHub commit of the pipeline (0d86cfe, 2026-07-24). Run records store the sha256 of the scripts they used. Comparison:

| script | /home/ben/code/projects/free-energy/csbrt-gcmc-fep checkout sha256 (first 8) | what the runs recorded |
|---|---|---|
| `prepare_fep.py` | 3195ef9b | S1: 3195ef9b (match). S2: f3b1e696 (= GitHub commit 9fc64e8, "Fix free-leg ligand placed outside its solvent cavity"). S3, S4, S5: 8c5add16 (= `thira:/home/moshe/cry/project_2/scripts/prepare_fep.py`, file time 2026-08-05 19:12, not on any GitHub branch; branch `fix/fep-leg-frame-registration` 7d23809 has 7c322b93). Source: `fep_preparation.complete.json` key `signature.implementation.source_sha256`, 52 of 52 edges per series agree. |
| `ev71_loch_common.py` | fe6e8900 | S0: fe6e8900 (match) |
| `ev71_equilibrate.py` | 95f78b45 | S0: 95f78b45 (match) |
| `ev71_production.py` | bdd5b896 | S0: bdd5b896 (match) |
| `pipeline_utils.py` | f13dc1d2 | S0, S1: f13dc1d2 (match). S2, S3, S4, S5: cb31089e |
| `prepare_ev71_system.py` | f2004de4 | S0: 5a0507f2 (NOT the checkout; the checkout equals `thira:/home/moshe/cry/project_2/scripts/prepare_ev71_system.py.bak-e2b88b58`; the 5a0507f2 text was not found on disk) |
| `run_fep_leg.py` | a7aa81e6 | S3, S5 recorded 040c64d7 (= `thira:/home/moshe/cry/project_2/scripts/run_fep_leg.py`). S1/S2 hash not checked. |
| `run_ev71_pipeline.py` | 90fe2230 | S0 `pipeline_timing.json`: 90fe2230 (match) |

So: S0 values from the checkout are valid for S0. FEP values must come from each series' own `config.yaml` and markers (done below), not from the checkout's `somd2_config.yaml`.

## (a) Protein preparation, EV-A71 2A (S0 to S5)

- Input receptor: `ev71_2a_x7339a_template_prepared.pdb`, sha256 08946235c585777a803117dfac9df85c9f55aabf2575fb96f55bd05fd26b728f (REC: `thira:/home/moshe/cry/project_2/runs/ev71-density-series/x7259a/rep1/preparation/preparation.complete.json` key `signature.receptor_sha256`; same hash from `sha256sum` of `thira:/home/moshe/cry/project_2/openbind_ev71_2a_pyrrolidine_benchmark_release/receptor/`). The file header reads "REMARK 1 CREATED WITH OPENMM 8.5.1, 2026-04-25" (same file, line 1).
- Provenance: OpenBind EV-A71 2A benchmark from Zenodo record 20026661, receptor "prepared template", repo by Corin Wagen (thira:/home/moshe/cry/project_2/README.md line 3 "This repository contains selected structures and results from the OpenBind EV-A71 2A benchmark", line 20 Zenodo and CC0, line 22 "Corin Wagen, with assistance from GPT 5.5").
- How the receptor was protonated, which pH, which tool, whether loops or caps were built: NOT RECORDED. The pipeline only states that it "preserves the supplied receptor protonation" (`thira:/home/moshe/cry/project_2/README.md`, Loch GCMC pipeline item 1).
- What the pipeline does to it (CODE, `prepare_ev71_system.py` function `normalize_receptor`; the 5a0507f2 version that ran is not on disk, so this is the checkout's version, flagged):
  - requires one chain A, one TER, no HETATM, no altlocs, no insertion codes, consecutive residue numbers, explicit hydrogens;
  - names histidines from the hydrogens present: HD1 and HE2 gives HIP, HD1 only HID, HE2 only HIE;
  - renames the N-terminal backbone H to H1.
- Recorded result for x7259a rep1 (REC, same marker, key `receptor_normalization`): chain A, residues 7 to 145 (139 residues, 139 C-alpha), 2097 atoms, 1023 explicit hydrogens, histidine templates `A:104 HIE`, `A:118 HID`, `A:21 HID`, `A:25 HID`, `A:71 HID`, `A:97 HID`. Residue-name counts in `receptor_input.pdb` (from `grep`): 6 CYS, 5 HID, 1 HIE; no CYX, CYM, ASH, GLH.
- Protein force field ff14SB (`leaprc.protein.ff14SB`), water TIP3P (`leaprc.water.tip3p`), AmberTools 24.8 (REC: marker key `signature.parameterization`; tleap input `preparation/solvate.in`).
- Solvation: `solvateOct complex TIP3PBOX 10.000`, then `addionsrand complex Na+ 0` and `Cl- 0` (neutralise only; no added salt) (REC: `preparation/solvate.in`). For x7259a rep1, leap.log says "3 Na+ ions required to neutralize" (REC: `preparation/leap.log`), box edge 62.35 A, truncated octahedron angles 109.47 deg, 4570 waters, 15868 atoms, total charge 0.004 (REC: marker key `audit`).
- Pocket waters, ions and cofactors: none kept (the pipeline refuses HETATM). Crystal waters: not in the input file (no HETATM).
- Whether crystal structure resolution or refinement criteria were checked: NOT RECORDED.

## (b) Ligand preparation and charges (S0 to S5)

- Ligands: `pyrrolidine_32_rowan_docked_poses.sdf`, 32 records, sha256 8f0afb0b4c3daa79ef116048941f96f8118cc7020901c06ceeb93750fb37c130 (REC: `thira:/home/moshe/cry/project_2/runs/ev71-density-series/x7259a/rep1/inputs/manifest.json`). These are Rowan analogue-docked top poses; SDF fields include `source_pose_type`, `pose_rmsd_heavy_atom_no_fit_min_A`, `charge`, `multiplicity` (REC: that SDF). How Rowan docked them: NOT RECORDED here.
- Charge states: formal charge is read from the SDF `charge` field and must equal the RDKit graph formal charge (CODE: `prepare_ev71_system.py` `ligand_record`). All 52 edges in S1 to S5 record `charge_change` 0 and `state_a_charge` 0 (REC: `fep_preparation.complete.json`, counted over all edges of each series). No pKa prediction was used.
- Parametrisation (REC, marker key `signature.parameterization`; command REC in `preparation/antechamber.log` line 1): `antechamber -fi sdf -fo mol2 -c bcc -nc <charge> -m 1 -rn LIG -at gaff2`, then `parmchk2 -f mol2`, then tleap. So AM1-BCC charges (sqm, `qm_theory='AM1'`, `grms_tol=0.0005`, `scfconv=1.d-10`, `ndiis_attempts=700`, REC: `preparation/sqm.in`) and GAFF2. AmberTools 24.8 build `cuda_None_nompi_py312hbe1986e_101` in env `cry-loch-babel` (REC: marker key `ambertools`, conda record file name).
- Heavy-atom pose is checked to be unchanged by preparation, tolerance 0.01 A (CODE: `LIGAND_POSE_RMSD_TOLERANCE_ANGSTROM`, `prepare_ev71_system.py`); partial charges must sum to the formal charge within 0.01 (CODE).
- For FEP the ligand parameters come from the replica 1 preparation of each ligand (`.../ligand/rep1/preparation`) for both states, whatever replica supplied the bound frame (REC: every manifest row, e.g. `thira:/home/moshe/cry/project_2/fep_manifest.tsv` columns `state_a_preparation`, `state_b_preparation`).
- Free-leg solvation (REC: `setup/state_a_free.in` in each edge): `source leaprc.gaff2`, `source leaprc.water.tip3p`, `solvateOct LIG TIP3PBOX 10.000`, `addionsrand LIG Na+ 0`, `addionsrand LIG Cl- 0`.

## (c) Endpoint GCMC / density series (S0 only)

Every value below is REC from `thira:/home/moshe/cry/project_2/runs/ev71-density-series/<ligand>/rep<N>/{equilibration,production}/*.complete.json`, key `signature` and `signature.physical_protocol`. The same values appear in all 192 runs (checked with `jq ... | sort | uniq -c`: one distinct value for each stage). Line numbers are for `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/scripts/ev71_loch_common.py` (script hash matches).

| item | value | source |
|---|---|---|
| engine | Loch GCMCSampler with OpenMM through Sire; loch 2025.2.0, sire 2025.4.0, OpenMM 8.4.0, mdtraj 1.11.1, python 3.12.13 | marker `signature.implementation` (module_versions) |
| temperature | 300 K | `ev71_loch_common.py:16` |
| integrator | `langevin_middle`, friction 1.0 per ps | `:18`, make_dynamics |
| timestep | 2.0 fs | `:26` and `physical_protocol.timestep_fs` |
| constraints | `h_bonds`; no HMR | `physical_protocol.constraint` |
| electrostatics | PME, cutoff 12 A, switching from 1.0 nm, Ewald error tolerance 5e-4, dispersion correction off | `:19-21` and `configure_ludovic_nonbonded` |
| pressure | 1 bar, MC barostat every 25 steps, NPT stage only | `:28`, `:32`; production and UVT stages call make_dynamics without pressure (CODE: `ev71_equilibrate.py`, `ev71_production.py`), so they are constant volume (derived from code, not stated by a record) |
| C-alpha restraint | harmonic `k*periodicdistance^2`, k = 100 kJ/mol/nm^2, in UVT1, UVT2 and production; not in NPT (CODE) | `:29`, `add_ca_restraints` |
| COM motion removal | every step | `:31` |
| minimisation | `LocalEnergyMinimizer`, tolerance 10 kJ/mol/nm, max iterations 0 (UVT1 only) | `:30`, `ev71_equilibrate.py` |
| GCMC sphere | reference `resname LIG`, radius 10 A | `physical_protocol.sphere_radius`, `ev71_loch_common.py:22`, `make_sampler` |
| excess chemical potential | -6.09 kcal/mol | `:23` |
| standard volume | 30.345 A^3 (Loch library default is 30.543 A^3, so this is set explicitly) | `:24`; LIB default from thira `automated-fep/.../loch/_sampler.py` signature line 76 |
| ghost (buffer) waters | 45 | `:25` |
| bulk sampling probability | 0.0 | `physical_protocol.bulk_sampling_probability` |
| Adams value B | NOT RECORDED (Loch derives it from mu_ex, V0, sphere volume and T; not written to any log read) | |
| batch size | 50 | `:33`, marker `signature.batch_size` |
| platforms | GCMC: CUDA with nvcc; MD: CUDA; precision `mixed` | marker keys `gcmc_platform`, `md_platform`, `precision` |

Stage schedule (REC marker keys; step counts are the recorded factors, totals are derived):

| stage | cycles | GCMC attempts per cycle | MD steps per cycle | other | seed (x7259a rep1) |
|---|---|---|---|---|---|
| UVT1 | 100 | 1000 | 5 | 10000 initial attempts after minimisation; report every 100 steps | 35260714 |
| NPT | n/a | n/a | n/a | 1,000,000 steps in one run; report every 2500 | 35260715 |
| UVT2 | 125 | 800 | 2000 | report every 500 | 35260716 |
| production | 2500 | 200 | 2000 | one frame per cycle (2500 frames, DCD); report every 500 | 35260717 |

Derived: NPT 1,000,000 x 2 fs = 2 ns (matches `moshe/protocol_record.json`); UVT2 125 x 2000 x 2 fs = 0.5 ns (same file); production 2500 x 2000 x 2 fs = 10 ns, frame spacing 4 ps. Wall time for x7259a rep1 production 1924.3 s (REC: `production.complete.json` key `wall_seconds`), UVT1 33.4 s, NPT 389.7 s, UVT2 104.8 s.

Order inside a production cycle: MD first, then GCMC move, then frame written (CODE: `ev71_production.py` loop). In UVT1 and UVT2 the GCMC move comes first. Initial velocities: `setVelocitiesToTemperature(300 K, seed)`.

Seeds (REC, `thira:/home/moshe/cry/project_2/runs/ev71-density-series/_series_submissions/20260716T053049Z-1509066/tasks.tsv`; formula CODE `ev71_make_series_manifest.py` lines 18 to 19 and 82 to 86): task seed = 20260714 + ligand_index x 1,000,000 + (replica - 1) x 1000; stages use seed, +1, +2, +3. Example: ligand index 15 (x7259a), rep1 gives 35260714 (REC marker). `ev71_full_pipeline.slurm` uses a different formula, `BASE_SEED + (REPLICA-1)*1000`, with no ligand stride (CODE; used only for single-ligand runs).

Submissions: five directories under `_series_submissions` with identical 192-row `tasks.tsv`. Only `20260716T053049Z-1509066` has `common_analysis` and 386 log files. Slurm job 61761: 192 of 192 COMPLETED, started 2026-07-16 14:30:50, nodes k0, k1, k2, i0, i1, h0 (REC: `sacct -u moshe -X`). Per-task resources: 1 GPU, 16 CPUs, 32 GB, 72 h limit (CODE `ev71_density_series_task.slurm`; the submitter overrides memory to `GPU_MEMORY` 32G).

Density and site analysis (`ev71_density_sites.py`; REC marker `density_analysis.complete.json` key `signature`, same for all runs checked):

- sphere radius 10.0 A, grid spacing 0.5 A, Gaussian smoothing sigma 0.75 A, minimum relative density 1.5, minimum peak separation 2.4 A, site assignment radius 1.4 A, minimum site occupancy 0.20, maximum 250 sites, 5 blocks, ligand overlap cutoff 2.4 A, H-bond heavy-atom distance 3.5 A and angle 150 deg.
- Bulk water number density 0.0334 per A^3 (CODE: `BULK_WATER_NUMBER_DENSITY_A3`).
- Frames: all 2500 production frames; no frames discarded inside production (derived from the code, which has no discard argument). Alignment: C-alpha superposition onto the receptor PDB above.
- Common catalogue: sites from all runs merged by average linkage at 2.4 A, kept if present in at least 2 catalogues (CODE `ev71_merge_site_catalogs.py` `--merge-cutoff 2.4`; `ev71_finalize_density_series.slurm` `MINIMUM_CATALOG_SUPPORT` default 2). Result: 33 common sites, catalogue sha256 7a60c481d2203745f1a9765306fd601cbe6872d008e055f8f92df147da52a677 (REC: `.../common_analysis/series-density-analysis.json`).

## (d) Frame selection (what the FEP bound legs started from)

- Method: medoid replicate (CODE: `select_bound_frames.py` docstring and `select_for_ligand`). For each ligand, take the per-replicate occupancy vector over the shared catalogue sites (6 replicas, 33 shared sites), compute the mean vector, and choose the replicate with the smallest Euclidean distance to the mean. Its `*-production-final.{prmtop,rst7}` is the frame. The frame must contain zero all-zero (ghost) waters.
- Record: `thira:/home/moshe/cry/project_2/runs/ev71-density-series/bound_frames/selection_report.json`: 32 ligands selected, `failures` empty, `validated_ghost_free` true. Example: x6738a chose rep5, occupancy distance to mean 0.6023, replicate spread 1.0520, 33 shared sites, 4629 physical waters.
- Frames actually used (REC: `fep_preparation.complete.json` key `bound_input_coordinates`, all edges of each series): every one of S1, S2, S3 used the same 25 state-A ligand frames, e.g. x6738a rep5, x6832a rep4, x7011a rep1 ... x7491a rep5 (the list is identical across the 9 replicate directories). S4 uses 5 of them (x7026a rep3, x7161a rep1, x7190a rep4, x7247a rep4, x7433a rep5). So the replicas of one edge always start from the same bound coordinates; the water placement is not varied between replicates.
- Consensus frames (`build_consensus_frames.py`, output `thira:/home/moshe/cry/project_2/runs/ev71-density-series/bound_frames_consensus`, report `{"failures": []}`) exist, but no marker in S1 to S4 points at them. They were not used by any of the 12 arms read.
- Which state's frame: state A of each edge supplies the bound frame; state B has no frame (CODE `make_fep_manifest.py`). The state-A ligand is placed onto the ligand already in that frame by RMSD alignment with identity atom mapping (CODE `prepare_fep.py`).
- S5 manifest `thira:/work/ben/fep_ab/manifest.tsv` points at the same frames (REC: first row, same paths).

## (e) Mapping and network

- Network: Rowan OpenBind EV-A71 crystal ("XTAL") network, 52 edges over 32 ligands, 21 independent cycles (CODE/docs: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/README.md` section "Edge network"; edge file `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/fep_edges/rowan_xtal_edges_full.tsv`, 52 data rows). How Rowan chose the edges: NOT RECORDED. The pipeline did not build a network itself (no LOMAP, no OpenFE planner call).
- Edge count actually run: 52 per series for S1 to S4 (bound `config.yaml` count 52; `fep_leg.complete.json` counts in section 5.1). 51 for S5 (manifest without `x7317a_to_x7427a`).
- Atom mapping (CODE `prepare_fep.py`; identical call in the 3195ef9b and 8c5add16 versions): `BSS.Align.matchAtoms(ligand_a, ligand_b, timeout=30 s, complete_rings_only=True, max_scoring_matches=100)`; scoring function and other options are LIB defaults of BioSimSpace 2026.1.0 (not recorded). Edge rejected if fewer than 0.50 of the smaller ligand's heavy atoms map. Ring breaking, ring size change and charge change are refused unless flagged. Then `BSS.Align.rmsdAlign` of B onto A by the mapping and `BSS.Align.merge`.
- Recorded per edge: `mapped_atoms`, `mapped_heavy_atoms`, `mapped_heavy_fraction`, the atom pair list, `charge_change` (REC `fep_preparation.complete.json`). Example x6832a_to_x7135a (S1): 54 mapped atoms, 28 mapped heavy atoms, fraction 1.0.
- Solvent padding 10.0 A, mapping timeout 30.0 s, min mapped heavy fraction 0.5, all flags false except `align_to_bound_pose` true, same in every series (REC: marker `signature`, 52 of 52 edges per series).
- Merge frame handling differs by series (REC `prepare_fep.py` hash, section 0.1):
  - S1 (3195ef9b): one merge, aligned to the bound frame; the free leg was built around the unaligned ligand. The GitHub commit that fixed this (9fc64e8) states: with alignment on, "free-leg ligand lands 29 A outside its cavity ... (6/11 windows failed on rep2)".
  - S2 (f3b1e696): free-leg merge built first in the ligand input frame, then aligned and merged for the bound leg (commit 9fc64e8 message). The later script comment (8c5add16) says tLEaP `solvateOct` moves the solute by more than 10 A, so this version's free legs are suspect too; this is a reading of the comment, not a measurement.
  - S3, S4, S5 (8c5add16): one merge per leg, each aligned to that leg's own ligand, plus a placement check that fails if more than 40% of real ligand atoms lie within 2.0 A of another atom (CODE `LIGAND_CONTACT_ANGSTROM = 2.0`, `MAXIMUM_BURIED_LIGAND_FRACTION = 0.4`). Printed lines "ligand placement OK" appear 104 times in the S3 `_logs` (2 per edge) and 16 times per replicate for S4.
  - GitHub later added `verify_leg_frame` (7c322b93, branch `fix/fep-leg-frame-registration`, 2026-08-10); no run read used that version, and no marker read has a `frame_check` key.
  - Measured discriminator (REC, `grep` over `free/log.txt`, 52 edges per replicate, lines "Minimisation failed" that are not the PTX error 222; and the phrase "satisfying the constraints"): fep-runs-rep1 4 free logs affected, 14 lines; fep-runs-rep2 3 logs, 13 lines; rex-rep1 6 logs, 36 lines; rex-rep2 6 logs, 34 lines; rex2-rep1 0 and rex2-rep2 0. The phrase "satisfying the constraints" appears 18 times in fep-runs-rep1 free logs, 48 times in rex-rep1, 0 in rex2-rep1. Bound legs: 0 non-PTX minimisation failures in all three. `log.txt` is appended across attempts, so this counts attempts, not final failures. Not read: rep3 of each series.

## (f) FEP legs

All values in 5.1 are REC from the SOMD2 `config.yaml` written in each leg directory. Check run: for 24 keys (integrator, hmr, cutoff_type, pressure, temperature, lambda_schedule, equilibration_timestep, equilibration_constraints, minimise, shift_coulomb, shift_delta, taylor_power, com_reset_frequency, barostat_frequency, use_dispersion_correction, softcore_form, cutoff, h_mass_factor, constraint, perturbable_constraint, timestep, runtime, equilibration_time and the earlier set), `grep | sort | uniq -c` over all 984 `config.yaml` files of S1 to S4 (9 series x 104 + 3 x 16) returned one value each with count 984, so those values are the same in bound and free legs, in every edge and in all four series. The keys that differ between series are the ones in the table (num_lambda, energy_frequency, replica_exchange, randomise_velocities, save_crash_report; `runtime` is 5000 ps in all four).

### 5.1 S1 to S4 (GCMC off in the bound leg)

| item | S1 | S2, S3 | S4 | source key |
|---|---|---|---|---|
| ensemble | NPT | NPT | NPT | `pressure: 1 atm`, `temperature: 300 K` |
| pressure in the OpenMM system | MC barostat 1.01325 bar, every 25 steps | same | same | `barostat_frequency: 25`; the XML values are REC for a rex run, attributed to S2 by date only (inferred; crash dumps `thira:/home/moshe/cry/project_2/system_01c163cb.xml`, `system_0c4e4b13.xml`, 2026-08-04, lambda 0.8) |
| integrator | `langevin_middle` | same | same | `integrator` |
| friction | NOT RECORDED (LIB default of Sire inside somd2 2026.1.0) | same | same | not in `config.yaml` |
| timestep | 0.004 ps (4 fs) | same | same | `timestep` |
| equilibration timestep | 0.002 ps with constraints | same | same | `equilibration_timestep`, `equilibration_constraints: true` |
| hydrogen mass repartitioning | on, factor 1.5 | same | same | `hmr: true`, `h_mass_factor: 1.5`; log "Repartitioning hydrogen masses with factor 1.500" |
| constraints | `h_bonds`; perturbable `h_bonds_not_heavy_perturbed` | same | same | `constraint`, `perturbable_constraint` |
| electrostatics | PME | same | same | `cutoff_type: pme` |
| cutoff | 7.5 A | same | same | `cutoff` |
| Ewald tolerance | not in config; XML shows 0.0001 (S2 crash dumps only) | same | NOT RECORDED | XML `ewaldTolerance=".0001"` |
| switching function | none (XML `useSwitchingFunction="0"`, S2 dumps only) | same | NOT RECORDED | XML |
| dispersion correction | off | off | off | `use_dispersion_correction: false`; XML `dispersionCorrection="0"` |
| COM removal | every 10 steps | same | same | `com_reset_frequency: 10` |
| water model | TIP3P | same | same | from preparation (section a) |
| force fields | ff14SB, GAFF2, AM1-BCC | same | same | section a, b |
| lambda windows | 11, evenly spaced (`lambda_values: null`, `num_lambda: 11`; files `energy_traj_0.00000 ... 1.00000` step 0.1) | 11 | 21 (`num_lambda: 21`; files step 0.05) | `num_lambda` |
| lambda schedule | `standard_morph` (LIB: sire `LambdaSchedule.standard_morph`, somd2 2026.1.0) | same | same | `lambda_schedule` |
| softcore | `zacharias`, `shift_coulomb` 1 A, `shift_delta` 1.5 A, `taylor_power` 1, `beutler_alpha` 0.5, ghost bonded modifications on | same | same | `softcore_form` etc. |
| `charge_scale_factor` | 0.2 (not used by `standard_morph`) | same | same | `charge_scale_factor` |
| minimisation | on, then 100 ps equilibration per window | same | same | `minimise: true`, `equilibration_time: 100 ps` |
| production per window | 5000 ps | 5000 ps | 5000 ps | `runtime: 5000 ps` |
| energy sampling | every 1 ps | every 10 ps | every 10 ps | `energy_frequency` |
| frames, checkpoints | every 100 ps | same | same | `frame_frequency`, `checkpoint_frequency` |
| replica exchange | false | true | true | `replica_exchange` |
| randomise velocities | false | true (at the start of each exchange cycle; CODE comment in `thira:/home/moshe/cry/project_2/scripts/submit_rex_replicates.sh`) | true | `randomise_velocities` |
| restraints | none | none | none | `restraints: null` |
| `save_crash_report` | false | true | true | key |
| GCMC in the bound leg | off (`gcmc: false`) | off | off | `gcmc` |
| launch command | `somd2 <stream> --config thira:/home/moshe/cry/project_2/scripts/somd2_config.yaml --output-directory ... --platform cuda --max-gpus 1` | S2, S3: `--config /home/moshe/somd2_rex.yaml` | `--config /home/moshe/somd2_rex_lambda21.yaml` | `runner.stdout.log` line 1 |

Derived: S1 per leg = 11 windows x 5 ns = 55 ns of sampling; S4 = 21 x 5 ns = 105 ns. Replica exchange cycles per window = 5000 ps / 10 ps = 500 (CODE comment in `submit_rex_replicates.sh`, "expected: ~500"; not read from a log by me).

Replica-exchange details beyond the booleans (exchange scheme, neighbours): `num_energy_neighbours: null`, `terminal_flip_frequency: null`, `rest2_scale: 1.0` (no REST2) (REC). The swap algorithm itself is LIB (somd2 2026.1.0), not recorded.

Seeds: none set for SOMD2 (somd2 2026.1.0 has no seed option in `config/_config.py`; `grep seed` found none). Velocity seeds: NOT RECORDED.

Software (REC, `log.txt` header lines, same in S1 to S5): somd2 2026.1.0, sire 2026.1.0+a467b6b, biosimspace 2026.1.0, ghostly 2026.1.0 (S5 also loch 2026.1.0). Note `log.txt` is appended across attempts. Env `automated-fep` (conda-meta file names, `/home/moshe/miniforge3/envs/automated-fep/conda-meta`): python 3.12.13, openmm 8.4.0, ambertools 24.8 (`cuda_None_nompi_py312h3d27ab6_102`), cuda-version 12.8, cuda-nvvm 12.8.93, pymbar 4.2.0, alchemlyb 2.5.0, parmed 4.3.1, mdtraj 1.11.1, rdkit 2025.09.5, lomap2 3.3.0.

Completion counts (REC, `fep_leg.complete.json` per leg, from `ls`):

| series | bound legs complete | free legs complete |
|---|---|---|
| S1 rep1, rep2, rep3 | 52, 52, 52 | 51, 51, 51 |
| S2 rex-rep1, 2, 3 | 52, 52, 52 | 46, 46, 46 |
| S3 rex2-rep1, 2, 3 | 52, 52, 52 | 52, 52, 52 |
| S4 rex-lambda21-rep1, 2, 3 | 8, 8, 8 | 8, 8, 8 |

Slurm (REC, `sacct -u moshe -X`): S1 first launch job 65970 (2026-07-24, 52 tasks, 0 completed; log shows `CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)` in `fep-runs-rep1/x6832a_to_x7135a/bound/log.txt`); later arrays 66049, 66126, 66135 (51 of 52 COMPLETED each). Job 66290 (2026-07-31, 44 of 52 COMPLETED) is later than the last S1 marker (2026-07-30) and probably belongs to `fep-runs-failed-0731` (inferred, not checked); other arrays also exist. S2 arrays 67746, 67748, 67750 (46 of 52 COMPLETED). S3 arrays 68027, 68029, 68031 (52 of 52). S4 arrays 68230, 68232, 68234 (8 of 8). Which array was which replicate: NOT RECORDED (not read from a record). Per-task resources: 1 GPU, 8 CPUs, 32 GB, 72 h (CODE `fep_edge.slurm`).

### 5.2 S5 GCMC A/B (`thira:/work/ben/fep_ab`)

Each arm is an `.env` file (REC: `thira:/work/ben/fep_ab/arms/*.env`), config in `thira:/work/ben/fep_ab/configs/`, and per-leg `config.yaml`/`arm.json`.

- Common to all arms (REC `config.yaml` read for every run directory): runtime 2500 ps per window (not 5000), 11 windows, 4 fs, 100 ps equilibration at 2 fs, energy every 1 ps, cutoff 7.5 A, HMR 1.5, `h_bonds_not_heavy_perturbed`, no replica exchange, no randomised velocities. Edge count: 51 for gcmc_on and gcmc_off, 4 for each single-parameter arm. For gcmc_on, gcmc_off and gcmc_radius4 (rep1) I also read from the preparation markers: ligand charge and charge change 0, padding 10.0 A, mapping timeout 30.0 s, minimum mapped heavy fraction 0.5, ring and charge flags false, `align_to_bound_pose` true; and from `config.yaml` (both legs): equilibration_timestep 0.002 ps with constraints, `langevin_middle`, HMR, barostat frequency 25, 1 atm, 300 K, `h_bonds`, `standard_morph`, zacharias softcore, shift_coulomb 1 A, shift_delta 1.5 A, minimise true, no dispersion correction, COM reset 10. The other single-parameter arms were not read for these keys.
- Prepare script 8c5add16, run script 040c64d7, `fep_edge.slurm` eab52d5a in `thira:/work/ben/fep_ab/scripts` (sha256).
- GCMC on (`gcmc_on`, rep1 to rep3, 51 edges each): launch command REC `runner.stdout.log` line 1: `--gcmc --gcmc-selection 'resname LIG' --gcmc-radius '10 A' --gcmc-num-waters 45 --gcmc-standard-volume '30.345 A^3' --gcmc-excess-chemical-potential '-6.09 kcal/mol' --gcmc-bulk-sampling-probability 0.0`.
- GCMC move frequency: `gcmc_frequency: null` in the config, and the log states "'gcmc_frequency' not specified. Setting to 'energy_frequency' of 1 ps." (REC: `thira:/work/ben/fep_ab/runs/gcmc_on/rep1/x6738a_to_x7024a/bound/log.txt`). So one GCMC move every 1 ps of dynamics. In each window 100 GCMC moves are also done before the 100 ps equilibration (CODE: thira somd2 `_runner.py` line 630 "Equilibrating with GCMC moves", installed version, loop `for i in range(100)`).
- Attempts per GCMC move and batch size: LIB, loch 2026.1.0 `_sampler.py` signature lines 81 to 83 (`grep -n`, same file): `batch_size=1000`, `num_attempts=10000`, `num_threads=1024`; somd2 does not pass them (thira `somd2/runner/_base.py` line 890 starts `_gcmc_kwargs`; it lists bulk_sampling_probability, excess_chemical_potential, num_ghost_waters, radius, reference, standard_volume, tolerance and others, not num_attempts or batch_size). Not recorded by the run.
- GCMC seed: loch `seed=None` (LIB, same signature line 104); NOT RECORDED.
- Adams value: derived inside Loch, NOT RECORDED.
- Ghost-water files `gcmc_ghosts_<lambda>.txt` have 25 lines per window (REC, `wc -l`), i.e. one per 100 ps frame.
- A Loch/nvcc fix: `thira:/work/ben/fep_ab/shim/sitecustomize.py` injects `LOCH_NVCC` (set in `_gcmc_base.env` to `/home/moshe/miniforge3/envs/cry-loch/bin/nvcc`); it does nothing when `LOCH_NVCC` is unset, so the off arm runs unmodified. Reason (docstring): loch 2026.1.0 passes `nvcc=None` to pycuda compile.
- GCMC off (`gcmc_off`, rep1 to rep3, 51 edges): `FEP_GCMC=0`; the recorded `gcmc_*` values in its config (`radius 4 A`, `num_waters 20`, `standard_volume 30.543`, `bulk 0.1`) are somd2 library defaults and are unused.
- Single-parameter arms, rep1 only, 4 edges each (REC: `thira:/work/ben/fep_ab/arms/*.env`, `config.yaml`): `gcmc_freq2ps`, `gcmc_freq5ps`, `gcmc_freq10ps` (`gcmc_frequency` 2, 5, 10 ps), `gcmc_radius4`, `gcmc_radius6` (radius 4 A, 6 A), `gcmc_bulk01` (bulk probability 0.1), `gcmc_ghosts20` (20 ghost waters).
- Jobs: 78696 (45 tasks: 42 COMPLETED, 3 FAILED), 78700 and 78704 (51 tasks each: 48 COMPLETED, 3 FAILED) for gcmc_on rep1 to rep3 (my mapping of job to replicate is by `arm.json` job field for rep1 only, so treat as approximate), failures recovered by 78993 to 78996, 3 tasks each); 78862, 78868, 78874 (gcmc_off, 42 of 45 COMPLETED, 3 FAILED each). Nodes k, i, h, j (REC `sacct -u ben`).
- The registered design in `/home/ben/code/projects/water-network/gcmc-miel/gcmc_ab/context.toml` line 72 says "six EV-A71 2A edges"; the run directories hold 51 edges per replicate. See conflicts.

### 5.3 S6 and S7

- S6 (`thira:/work/ben/ev71_nogcmc/smoke_nogcmc.slurm`): `--profile smoke` (500 NPT steps, 3 production cycles per its own comment), `--no-gcmc`, seed 12345, ligand x7259a. Plumbing only, not a method. Moshe-account jobs "nogcmc-smoke" 68191 to 68193 show COMPLETED in `sacct -u moshe` (2026-08-06); the script header says a job 68193 died in the audit. Separately, four logs `nogcmc-smoke-77241.out`, `77405`, `77406`, `77573` exist in thira:/work/ben/ev71_nogcmc/logs (not read). The outcome of the no-GCMC smoke test is therefore not established here.
- S7 (`/home/ben/code/projects/free-energy/experiments/ev71_gci_titration_pilot/Snakefile` header): 36 Adams values from -30 to -4, 4 A sphere at HS001 of x7259a rep1 uvt2 restart, 625 cycles of 400 GCMC attempts and 4000 MD steps, report every 500, first 125 cycles discarded, 5 blocks of 100; OpenCL for GCMC and MD on paros (RTX 4000 Ada, driver 550.127, CUDA 12.4) because CUDA failed with PTX error 222. B_equil -8.04 for a 4 A sphere. Environment `/home/ben/miniforge3/envs/loch-gcmc` (versions not read).

## (g) Analysis and network fit

- Edge free energy (CODE `analyse_fep.py`, hash 5b027cf0 in both /home/ben/code/projects/free-energy/csbrt-gcmc-fep and `thira:/home/moshe/cry/project_2`; `thira:/work/ben/fep_ab/scripts` too): `BSS.FreeEnergy.Relative.analyse(<leg dir>)` with default arguments for each leg, then `BSS.FreeEnergy.Relative.difference(pmf_bound, pmf_free)`. Definition written in each `analysis.json`: `delta_delta_g_binding = delta_g_bound - delta_g_free`. Output example (REC `thira:/home/moshe/cry/project_2/runs/fep-runs-rep1/x6832a_to_x7135a/analysis.json`): ddG and its uncertainty as strings with units, `bound_adjacent_overlap_minimum`, `free_adjacent_overlap_minimum`, both PMFs and both overlap matrices.
- Estimator: MBAR through alchemlyb AutoMBAR (LIB: BioSimSpace 2026.1.0 `FreeEnergy/_relative.py` line 394, `analyse(work_dir, estimator="MBAR", method="alchemlyb")`; pymbar 4.2.0, alchemlyb 2.5.0). `PYMBAR_DISABLE_JAX=1` (CODE `fep_edge.slurm`). Whether equilibration detection or subsampling ran: the BioSimSpace code has auto-equilibration and decorrelation options (`_relative.py` lines 1187 to 1260); which were on by default I did not read; NOT RECORDED by the run. No time truncation is passed by `analyse_fep.py`.
- Uncertainty: MBAR analytical standard error (REC `relative_binding_free_energy[1]`); bootstrap: none.
- Overlap: minimum of the two adjacent off-diagonal elements per leg (CODE `adjacent_overlaps`).
- Network fit (CODE `aggregate_fep_network.py`, hash 1bbe95f9 in /home/ben/code/projects/free-energy/csbrt-gcmc-fep, `thira:/home/moshe/cry/project_2` and `thira:/work/ben/fep_ab/scripts`): weighted least squares per connected component, rows are edges, design -1 at state A and +1 at state B, one anchor ligand (alphabetically first node) fixed at 0, weight 1/uncertainty applied to both design and values (so inverse-variance weighting), `numpy.linalg.lstsq`, covariance `pinv(W^T W)`, uncertainty floor 1e-6 if reported 0. Output per edge: fitted ddG, residual, standardised residual.
- Comparison to reference (CODE `compare_to_rowan.py`, hash f1e8787f in /home/ben/code/projects/free-energy/csbrt-gcmc-fep and `thira:/home/moshe/cry/project_2`): edge ddG against Rowan's per-edge column (default `xtal_nagl_ddg_kcal_mol`; also `docking_am1bcc_0local`, `docking_am1bcc_4ns`), orientation matched; ligand dG mean-centred over common ligands; Pearson, Spearman, MUE, RMSE, mean signed error; experimental dG = column `experimental_delta_g_kcal_mol` or else -1.364 x pKD (an approximate 298 K constant in the code). The OpenBind release README states dG = -RT ln(10) pKD at 298.15 K. The compare runs are `rowan_comparison*` directories (REC).
- Pooling over replicates (`thira:/home/moshe/cry/project_2/runs/_fits/{fep-runs-pooled, rex-pooled, rex2-pooled, rex2-pooled-final}` with per-edge `analysis.json` and `network_analysis`): how the per-edge values were pooled (mean? weighted?) is NOT RECORDED; the producing script was not found. `thira:/home/moshe/cry/project_2/scripts/fep_scorecard.py` docstring states "our per-edge estimate is the mean over available replicates" (CODE, may not be the pooling used).
- Replicate range and the diagnosis statistics are in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/FEP_SCATTER_DIAGNOSIS.md` (written by hand on 2026-09-04, no producer; not a method record).
- Claimcheck adjudication of these numbers is outside this file (experiments `gcmc_fep_scatter`, `gcmc_ab`, `gcmc_fep_paper_atoms`).

## (h) Software versions and hardware

- Endpoint env `cry-loch-babel` (`/home/moshe/miniforge3/envs/cry-loch-babel/conda-meta`): python 3.12.13, openmm 8.4.0, sire 2025.4.0, loch 2025.2.0, biosimspace 2025.4.0, ambertools 24.8 (`..._hbe1986e_101`), mdtraj 1.11.1, pymbar 4.2.0, alchemlyb 2.5.0, rdkit 2025.03.6, parmed 4.3.1, openbabel 3.1.1, cuda-version 12.6, cuda-nvvm 12.6.85. Run records agree: loch 2025.2.0, OpenMM 8.4.0, mdtraj 1.11.1, ParmEd 4.3.1, rdkit 2025.3.6, python 3.12.13.
- FEP env `automated-fep`: see 5.1 (somd2 2026.1.0, sire 2026.1.0, loch 2026.1.0, openmm 8.4.0, cuda-version 12.8).
- Cluster `thira`: partition `all`. Node types (REC: `sinfo -o "%N %P %G"`): `m0` RTX PRO 4500 Blackwell x1; `h0,h1,i0,i1` GeForce RTX 3090 x2 each; `j0,j1` RTX 4090 x2; `k0,k1,k2,l0` RTX 4000 Ada x2; `g0,g1` RTX 2080 Ti x2. S0 ran on k0, k1, k2, i0, i1, h0. S1 to S4 ran on k, i, h, j and g nodes (REC `sacct` NodeList); per-task GPU not mapped to results. S5 ran on k, i, h, j.
- Driver limit on thira: max CUDA 12.8 (CODE comment in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/scripts/environment-fep.yml`); earlier PTX failures: `CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)` in S1 first launch.
- OS, driver version number, GPU memory per task, CPU model: NOT RECORDED in the runs read.

## 9. CRY1 series (different protein), only what was found

### S8 CRY1 AN139 to KL101 (`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/aldo`, source host thira, `/home/aldo/cry1_fep_handoff_20260805`)

- One edge, neutral ligands; final campaign: 12 windows `0.0, 0.1, ..., 0.9, 0.95, 1.0`, 5 ns per window, 2 fs timestep, 100 ps equilibration, 300 K, 1 atm, MBAR, no bound-leg GCMC; 2 bound replicas and 4 free replicas, 72 of 72 windows complete (REC: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/aldo/HANDBACK_AN139_to_KL101_FEP.md` section 1 to 2; matching `config.yaml` keys in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/aldo/configs/fep-runs/refined_2fs/rep1/AN139_to_KL101_rep1/bound/config.yaml`: cutoff 7.5 A, PME, `h_bonds`, HMR 1.5, `langevin_middle`, softcore zacharias, no REX).
- The original 4 fs, 11-window run produced NaN kinetic energies at lambda 0 to 0.6 (job 68003, cancelled) (REC: handback).
- Bound frames were two independently relaxed AN139 frames imported from a legacy endpoint by `import_legacy_fep_endpoint.py` (REC: file list `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/aldo/provenance/code`); whether those frames were from Loch GCMC runs: not established by me.
- Pipeline commit: csbrt-pr `280b3ded2ca1a825c2adf5cfc49341ca12273a75` plus an uncommitted import script (REC: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/aldo/provenance/repository.txt`).
- Receptor, protonation and ligand details for this edge: the preparation marker has no receptor hash (`receptor_sha256` null in `data/preparations/AN139/preparation.complete.json`): NOT RECORDED.

### S9 CRY1 7DLI preparation (`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/protein_prep`)

- PDB 7DLI chain B plus 170 crystal waters; six-residue loop FFQQFF modelled with Boltz-2 v2.2.1 (holo, single-sequence), grafted; PDBFixer, protonation at pH 7 with PDB2PQR 3.7.1 and PROPKA 3.5.1 (hydrogens then placed by OpenMM); OpenFE 1.10.0, OpenMM 8.4.0, Amber ff14SB, OpenFF Sage, TIP3P, AM1-BCC; minimise, NVT, NPT, production on OpenCL, RTX 4000 Ada (CODE/doc: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/protein_prep/md_workflow.md` section 2.1 to 2.2; `scripts/4_run_md.py`).
- This is the EV-A71-free protein-preparation reference in the repo. The EV-A71 receptor was not prepared this way.

## GitHub

- Remote: `git@github.com:BenCree/csbrt-gcmc-fep.git` (REC: `git -C /home/ben/code/projects/free-energy/csbrt-gcmc-fep remote -v`). `gh` is not authenticated here (`gh auth login` required), so other repositories of the owner could not be listed.
- Read through a clone in the scratchpad (`git clone`), branches (REC: `git ls-remote origin`): `main` bca206b (2026-10-05), `legacy/loch-fep-pipeline` 207a2af, `fix/free-leg-frame-mismatch` 9fc64e8, `fix/partial-checkpoint-restart` 5762700, `fix/fep-leg-frame-registration` 7d23809, `add-campaign-analysis-scripts` 9c52a7c, `consolidate/single-pipeline-tree` 1989cae, `feature/pose-exploration` b8fef1f, `claude/magical-noether-ich1wi` 3a2b36a (2026-12-01, latest; README says the frame fix is not on `main`).
- Local checkout `/home/ben/code/projects/free-energy/csbrt-gcmc-fep` is on a local branch `gcmc-ab-tests`, last commit 6091136 (2026-09-30), and does not contain `csbrt/` or `docs/` that are on GitHub; `aldo/` and `moshe/` are untracked there.
- `thira:/home/moshe/cry/project_2/scripts/.csbrt_sync.json` records the thira scripts were synced from ref `fix/partial-checkpoint-restart`, commit e2b88b581eb89573c1bf0176f5d2d860a37efac0.
- On `claude/magical-noether-ich1wi` I read `docs/paper/NOTES.md` (a draft for the GCI paper, not this campaign) and grepped `docs/hparam_sweep_handoff.md` (it states the frame fix is merged on that branch but not on `main`, and asks "which code the GCMC A/B campaign and the standard replicates actually ran"; section 0.1 above answers that from the run markers). `docs/rex_hpc_commands.md` and the `handover/` notebooks on GitHub were listed and not read; the local `moshe/` notebooks are the same material.

## Conflicts between sources

1. `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/scripts/somd2_config.yaml` (11 windows, 5 ns, `replica_exchange: false`, 1 ps energy) and the README text describe S1 only. S2 to S4 used REX configs under `/home/moshe/`; S5 used 2.5 ns. The checkout's yaml does not describe S2 to S5.
2. `fep_edge.slurm` default `FEP_GCMC=0`; `fep_leg.slurm` default `FEP_GCMC=1` (CODE, both in /home/ben/code/projects/free-energy/csbrt-gcmc-fep). Per-leg `gcmc: false` in S1 to S4 (REC) shows the edge script was used. `thira:/work/ben/fep_ab/fep_ab.sbatch` comments say the `fep_leg.slurm` default was removed in the copy.
3. Pressure: endpoint 1 bar (S0), SOMD2 `1 atm`, which the OpenMM XML shows as 1.01325 bar.
4. Cutoff: 12 A with switching from 10 A in S0; 7.5 A with no switching in S1 to S5. Different engines and settings; not a mistake, but never quote one for the other.
5. Edge count: 52 (README, `thira:/home/moshe/cry/project_2/fep_manifest.tsv`, S1 to S4 leg directories) against 51 (`thira:/home/moshe/cry/project_2/fep_manifest_51.tsv`, S5 runs, `FEP_SCATTER_DIAGNOSIS.md` "51 edges present in all three replicates"). S1 free legs complete for 51 of 52; S2 for 46 of 52.
6. Frame selection: README says medoid; `bound_frames_consensus` exists. All 12 arms used medoid frames (REC).
7. `prepare_fep.py`: /home/ben/code/projects/free-energy/csbrt-gcmc-fep checkout equals the S1 version (3195ef9b), which GitHub commit 9fc64e8 and `moshe/references/fep.md` call defective for the free leg; S2 used f3b1e696, S3 to S5 used 8c5add16 (thira working copy not on GitHub); `fep.md` says the final fix was on 2026-08-10 and "older markers are invalid". Whether S1's free legs are usable is therefore disputed between the commit message ("6/11 windows failed on rep2") and the completion markers (51 of 52 free legs complete).
8. `prepare_ev71_system.py`: /home/ben/code/projects/free-energy/csbrt-gcmc-fep checkout f2004de4, run record 5a0507f2.
9. `cry-loch-babel` CUDA: `environment-fep.yml` comment says `cuda-version=12.8` "matches the validated cry-loch-babel endpoint environment"; conda-meta of `cry-loch-babel` shows cuda-version 12.6 and cuda-nvvm 12.6.85.
10. GCMC A/B design: `context.toml` title says six edges, three replicates; run directories hold 51 edges per replicate; GitHub `README.md` says "a 44-edge paired GCMC on/off FEP A/B". Three different counts.
11. GCMC radius and ghosts: S0 and S5 use 10 A and 45 ghosts; the somd2 config in S1 to S4 shows radius 4 A, 20 waters, standard volume 30.543 A^3 (library defaults, unused because `gcmc: false`); S7 uses 4 A.
12. Seed rule for single-ligand slurm (`ev71_full_pipeline.slurm`) differs from the series manifest formula (section c).
13. Temperature of the experimental conversion: simulations 300 K; `compare_to_rowan.py` uses -1.364 x pKD (about 298 K); release README uses 298.15 K.
14. `thira:/home/moshe/cry/project_2/scripts/somd2_config.yaml` has `overwrite: false`; the S1 leg `config.yaml` has `overwrite: true` (the runner adds `--overwrite` after a failed first attempt, CODE `run_fep_leg.py`).
15. Rowan SDF `charge`/`multiplicity` fields and the pipeline's check: consistent for all 32 where checked; no conflict, listed so it is not rechecked.
16. The paper template `/home/ben/code/projects/free-energy/experiments/gcmc_fep_paper/templates/gcmc_fep_paper.md.tmpl` line 135 says the paired-arm run configurations "are not staged". They are: thira:/work/ben/fep_ab/configs/*.yaml, thira:/work/ben/fep_ab/arms/*.env, and per-leg `config.yaml` in every run directory (read above). The statement is wrong as far as location goes; whether they are staged with the experiment directory is a separate matter and I did not check.
17. The same line says the sampler makes "one attempt every {{c:AB_PERIOD}}". The record shows one GCMC move every 1 ps (log line, section 5.2), and each move carries a Loch default number of insertion/deletion attempts (10000, library default, not recorded by the run). "One attempt" is not what the record says. The same line states the repo-wide fact "No random seed is set or recorded", which agrees with this file.
18. The same line gives 5 ns per window for all fep-runs arms (`WINDOW_TIME`): true for S1 to S4; the paired GCMC arms ran 2.5 ns (section 5.2).

## NOT RECORDED

1. Receptor protonation method, pH, loop/terminus handling and source of the hydrogens in the EV-A71 template (only OpenMM 8.5.1 and a date in the PDB header).
2. How Rowan docked the 32 poses; how Rowan chose the 52 edges.
3. Random seeds of every SOMD2 leg (S1 to S5), velocity seeds, and the Loch seed inside SOMD2.
4. Langevin friction in SOMD2 legs; Ewald tolerance and switching for S1, S3, S4, S5 (a crash dump of a rex run, attributed to S2 by date, is the only source). Not found in: every `config.yaml`, every `log.txt` header read, `somd2_config.yaml`.
5. Adams value B in S0 and S5; GCMC attempts per move and batch size in S5 (library defaults only). Not found in: the S5 `config.yaml` files, `log.txt`, `runner.stdout.log`, the S0 `*-gcmc.log` (a `head` of that log failed to print and I did not retry).
6. Whether MBAR used equilibration detection or decorrelation (BioSimSpace library options exist at `_relative.py` lines 1187 to 1260; the defaults were not read to the end). Not found in: `analyse_fep.py`, every `analysis.json`.
7. How per-replicate results were pooled in thira:/home/moshe/cry/project_2/runs/_fits/*. Not found in: the `_fits/*` directories (no script), `fep_scorecard.py` (docstring says mean over replicates, but it is not shown to be the producer).
8. Which Slurm array was which replicate in S1 to S4; GPU model per edge task; GPU driver version; CPU model; OS. Not found in: `sacct` fields read (NodeList only), `aldo/provenance/cluster_probe.txt` (says "nvidia-smi is unavailable on this node" for the frontend and lists RTX 3090, 2080 Ti, 4090 and 4000 Ada partitions), `aldo/provenance/local_preflight.json`, `moshe/HPC_INSTRUCTIONS.md` (only the rule that the CUDA build must not exceed the node driver). The max CUDA 12.8 value is a comment in `environment-fep.yml`, not a measured driver version.
9. The text of `prepare_ev71_system.py` version 5a0507f2 and `prepare_fep.py` f3b1e696 as files on thira (the latter is on GitHub 9fc64e8; 8c5add16 is only on thira).
10. Equilibration discard before density analysis: none was applied inside production (derived from code); no sensitivity to truncation recorded.
11. CRY1 S8: receptor and preparation signature fields are null.
12. Other repositories of the GitHub owner (needs authentication).
13. Hydration-site occupancy values per run are in `common_site_analysis/*site-metrics.csv`; they were not read here and no values from them are quoted.
14. The S0 acceptance record is `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/ev71_gcmc_validation_data/report/protocol_audit.csv`: columns include `status`, `profile`, `scope`; all 192 rows read `passed` (REC, `cut | sort | uniq -c`; the other count in that output is the header). It was grepped, not read in full.
