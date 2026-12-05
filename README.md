# csbrt-gcmc-fep

Automated workflow for hydration-aware grand canonical Monte Carlo (GCMC), Grand Canonical Integration (GCI), and relative binding free-energy (RBFE) calculations. The codebase is MIT licensed at `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/LICENSE`.

The canonical RBFE protocol on `main` uses `openfe 1.10.0` `RelativeHybridTopologyProtocol` with at least 1.5 nm solvent-leg padding and leg coordinate-frame verification. Legacy SOMD2 preparation code is preserved at `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt/prepare_fep_somd2_legacy.py`. Programme planning and live adjudicated status reside in one pair of root documents: `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/PLAN.md` and `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/STATUS.md`.

## Programme layout

| Directory | Contents | Absolute path |
|---|---|---|
| `csbrt/` | Unified pipeline package (`of3_prep.py`, `prepare_system.py`, `openfe_network.py`, Loch GCMC, `seeding.py`, OpenFE RBFE, `gci_rex.py`, SLURM wrappers, and `pytest` suite) | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/` |
| `experiments/` | Consolidated claimcheck experiment directories grouped by question | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/` |
| `envs/` | Pinned conda/mamba environment specifications and explicit platform lockfiles | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/` |
| `manifests/` | SHA-256 checksum manifests for shared datasets and cluster outputs | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/manifests/` |
| `literature/` | Master BibTeX database and SHA-256 literature index | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/literature/` |
| `docs/` | Protocol audits, reconciled GPU cost records, target surveys, and LaTeX/PDF reports | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/docs/` |
| `protein_prep/` | CRY1 (`7DLI`) loop-modelling workflows using Boltz-2 and OpenFold3 | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/protein_prep/` |
| `benchmarks/` | Workstation setup scripts and water-network validation suite | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/benchmarks/` |
| `handover/` | Nine executed reproduction notebooks for CRY1/AN139 and EV-A71 2A plus cluster notes | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/handover/` |
| `ev71_gcmc_validation_data/` | EV-A71 2A hydration-site validation figures, reports, and generator scripts | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/ev71_gcmc_validation_data/` |

## Experiment groups

Experiments are organized under `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/`. Compatibility links at `/home/ben/code/projects/free-energy/experiments/` and `/home/ben/code/projects/water-network/` resolve existing claimcheck paths.

| Group | Count | Scope | Absolute path |
|---|---|---|---|
| `free-energy` | 18 directories | RBFE engine benchmarks, EV-A71 2A scatter audits, GCI titration pilots, `hsp90_kung` OpenFE validation, water-regime atlas, and manuscript builds | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/` |
| `gcmc-miel` | 19 experiment directories and 4 index files | MACE-OFF23 and OrbMol-v2 rescoring on PLA15 and A71EV2A, GCMC sampler checks, and paired GCMC on/off SOMD2 comparisons | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/gcmc-miel/` |
| `water-network` | 19 directories | Crystal-water F1 classification, MD survival classification, desolvation terms, protonation spread, and SiaP water energy | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/` |
| `corpus` | 0 directories | Reserved directory for programme-level ontology graph aggregation | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/corpus/` |

## Environments

Two constraints govern package pinning. First, **CUDA must remain pinned to 12.8** because unpinned `cuda-nvcc` resolves to 12.9 and fails on 12.8-capped drivers with `CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)`. Second, OpenFold3 replaces Boltz-2 inside the unified `csbrt` stack because `boltz` pins `numpy<2.0` while `sire`, `loch`, and `mdtraj` require `numpy` 2.x.

| Environment | Spec file | Explicit lockfile | Purpose |
|---|---|---|---|
| `csbrt` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/environment.yml` | None | Unified OpenFold3, AmberTools, Loch, and OpenFE pipeline environment |
| `openfe2` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/openfe2.yml` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/openfe2.explicit.txt` | OpenFE 1.10.0, Gufe, and OpenMM RBFE execution and tests |
| `openfe` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/openfe.yml` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/openfe.explicit.txt` | Earlier OpenFE protocol environment |
| `openfe101` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/openfe101.yml` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/openfe101.explicit.txt` | OpenFE 1.0.1 reference environment |
| `loch-cuda124` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/loch-cuda124.yml` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/loch-cuda124.explicit.txt` | Loch CUDA 12.4 GCMC and GCI execution and tests |
| `loch-gcmc` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/loch-gcmc.yml` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/loch-gcmc.explicit.txt` | Loch GCMC and Sire environment |
| `gcmc` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/gcmc.yml` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/gcmc.explicit.txt` | General GCMC analysis environment |
| `grand` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/grand.yml` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/grand.explicit.txt` | `grand` GCMC comparison environment |
| `grandlig` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/grandlig.yml` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/grandlig.explicit.txt` | Ligand-compatible `grand` environment |
| `h08gcmc` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/h08gcmc.yml` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/h08gcmc.explicit.txt` | Pocket GCMC trace environment |
| `mdwater` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/mdwater.yml` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/mdwater.explicit.txt` | Plain MD water-retention analysis environment |
| `spiber-water` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/spiber-water.yml` | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/envs/spiber-water.explicit.txt` | Spiber water-trajectory analysis environment |

## Datasets and cluster manifests

All large inputs and cluster run trees remain outside git and are indexed with SHA-256 digests under `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/manifests/`.

| Manifest | Scope | Records | Absolute path |
|---|---|---|---|
| Shared datasets | 17 shared input datasets under `/home/ben/code/shared/data/` | 17 dataset rows | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/manifests/shared_datasets_manifest.tsv` |
| Cluster holdings summary | Index of 21 run directories on `paros` (2) and `thira` (19) | 21 directory rows | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/manifests/thira_gcmc_holdings_summary.tsv` |
| Local ignored experiment data | SHA-256 digests for large local data files under `experiments/` | 18,711 file rows | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/manifests/paros_gitignored_experiment_data.sha256.tsv` |
| `thira` and `paros` per-campaign manifests | 20 campaign-specific `.sha256.tsv` files (including `thira_fep_ab.sha256.tsv` with 43,666 entries) | 65,425 file rows across 20 files | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/manifests/` |
| `thira` `grand` checkout state | `git status` and local patch against upstream `grand` on `thira` | 2 files | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/manifests/thira_grand_status.txt` |

## Literature index

| Artifact | Contents | Records | Absolute path |
|---|---|---|---|
| Master BibTeX | Reference citations for GCMC, GCI, RBFE, and benchmark datasets | 45 entries | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/literature/gcmc_references_master.bib` |
| Literature manifest | SHA-256 digests and topics for 45 PDFs, 12 shared reviews, and 26 programme reports | 83 entries | `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/literature/literature_manifest.tsv` |

## Quick start and testing

Install and run the unified pipeline from `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/`. Stage contracts and the four OpenFE water modes (`unseeded_dry`, `crystal_retained`, `gcmc_seeded`, and refused `gcmc_active`) are documented in `ben@172.19.6.94:/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/README.md`.

```bash
cd /home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt
./install.sh
mamba activate csbrt
cp config.example.yaml run.yaml
csbrt --all --config run.yaml
```

Run the unit test suite in both `openfe2` and `loch-cuda124`:

```bash
/home/ben/miniforge3/envs/openfe2/bin/pytest /home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/tests
/home/ben/miniforge3/envs/loch-cuda124/bin/pytest /home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/tests
```
