# csbrt: hydration-aware GCMC + FEP workflow

Workflow from receptor and ligand inputs to relative binding free energies with explicit hydration protocols and grand-canonical water sampling:

```
preprocess -> equilibrate -> gcmc -> fep -> analysis
```

| stage | what it does | key tools |
|---|---|---|
| `preprocess` | model missing loop (explicit mmCIF template, optional ColabFold MSAs), graft into receptor, protonate at pH | OpenFold3, biopython, pdb2pqr/PROPKA |
| `equilibrate` | target-agnostic AM1-BCC/GAFF2 + ff14SB/TIP3P preparation, Loch UVT1 -> NPT -> UVT2 | AmberTools, Loch, Sire/OpenMM |
| `gcmc` | Loch MD/GCMC production + hydration-site density analysis | Loch, MDTraj |
| `fep` | select bound frames, build per-leg aligned perturbable systems, run SOMD2 RBFE with deterministic seeds | BioSimSpace, SOMD2 |
| `analysis` | network fit, benchmark/experiment comparison, torsional sampling diagnostics | numpy, mdtraj, rdkit, pymbar |

## Water modes

Four explicit `water_mode` settings control crystallographic water handling and bound-leg SOMD2 GCMC:

| `water_mode` | receptor crystal waters | pre-FEP Loch GCMC | bound-leg SOMD2 `gcmc` |
|---|---|---|---|
| `unseeded_dry` | stripped before `tleap solvateOct` | off | `false` |
| `crystal_retained` | `HOH`/`WAT`/`SPC` preserved (`SPC` -> `HOH`) | off | `false` |
| `gcmc_seeded` | preserved + Loch equilibration/production + per-replicate frame selection | on | `false` |
| `gcmc_active` | preserved + Loch equilibration/production | on | `true` (`gcmc_radius`, `gcmc_frequency`, `gcmc_num_attempts`, `num_ghosts`) |

## Install

```bash
./install.sh                 # or: ./install.sh <env-name>
mamba activate csbrt
```

Conda is required because OpenBioSim distributes `loch`, `somd2`, and `BioSimSpace` through conda channels, and AmberTools is conda-only. The `csbrt` package installs with pip on top of `environment.yml`:

```bash
mamba env create -f environment.yml
mamba activate csbrt

# CUDA torch for OpenFold3 (leaves the conda CUDA 12.8 toolchain untouched)
pip install --index-url https://download.pytorch.org/whl/cu126 torch==2.7.1
pip install openfold3 pdb2pqr==3.7.1 propka==3.5.1
pip install .
```

## Commands

Five per-stage commands plus one unified runner:

```bash
csbrt-preprocess   --config run.yaml
csbrt-equilibrate  --config run.yaml
csbrt-gcmc         --config run.yaml
csbrt-fep          --config run.yaml
csbrt-analysis     --config run.yaml

csbrt --all                              --config run.yaml
csbrt --from equilibrate --through gcmc  --config run.yaml
csbrt gcmc --water-mode crystal_retained --config run.yaml
csbrt --all --config run.yaml --dry-run
```

Two constraints in `environment.yml` must remain pinned:

1. **CUDA is pinned to 12.8**, not just `cuda-version`. An unpinned `cuda-nvcc` resolves to 12.9 and OpenMM fails on 12.8-capped cluster drivers with `CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)`.
2. **The structure predictor is OpenFold3, not Boltz-2.** `boltz` requires `numpy<2.0` and Chai-1 requires `numpy~=1.21`, whereas `sire`/`somd2`/`loch`/`mdtraj` require numpy 2.x.

### GPU requirement (preprocess stage only)

OpenFold3's Triton triangle kernels require Ampere or newer (SM >= 8.0) for hardware bf16. On Turing (SM 7.5, e.g. RTX 2080 Ti), pass `--runner-yaml runner_turing.yml`. Loch GCMC and SOMD2 FEP use OpenMM/CUDA and run on Turing.

## Run

```bash
cp config.example.yaml run.yaml    # edit paths, ligand, water_mode, pH
csbrt --all --config run.yaml
```

Set `profile: smoke` in the config for fast validation runs with reduced step counts (not a scientific trajectory).

## Cluster scale-out

```bash
./src/csbrt/submit_ev71_density_series.sh --dataset dataset.tsv --run-root runs/ --replicates 6
./src/csbrt/submit_fep_edges.sh --manifest fep_manifest.tsv --batch 20 --run-root runs/fep-runs \
    --rowan-edges <benchmark>.csv --experimental <affinities>.csv
```

Each stage records a SHA-256 checkpoint, so re-submitting completed work skips finished steps; editing a pipeline source file updates its signature and invalidates downstream markers.

## Diagnostics

- **Window overlap** (`analysis.json`): near-zero adjacent-window overlap indicates missing intermediate lambda windows.
- **Cycle closure** (`fep_network_analysis.json`): standardized residuals flag edges inconsistent with closed thermodynamic cycles.
- **Torsional sampling** (`csbrt.torsion_diagnostics`): counts dihedral state transitions and flags torsions with fewer than 10 transitions.
- **Seed ledger** (`seed_ledger.jsonl`): records requested and read-back OpenMM integrator/force seeds per lambda context when `--seed` is supplied to `run_fep_leg.py`.
