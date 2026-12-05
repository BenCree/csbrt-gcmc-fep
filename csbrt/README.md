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
| `fep` | prepare OpenFE `RelativeHybridTopologyProtocol` `Transformation` JSONs (with hydration shell handoff for `gcmc_seeded`) and execute deterministic OpenMM/Repex legs | OpenFE, Gufe, OpenMM, OpenMMTools |
| `analysis` | network fit, benchmark/experiment comparison, torsional sampling diagnostics | numpy, mdtraj, rdkit, pymbar |

## Water modes

Three OpenFE `water_mode` settings control crystallographic and pre-equilibrated water handling (`OPENFE_WATER_MODES`):

| `water_mode` | receptor crystal waters | pre-FEP Loch GCMC | OpenFE bound-leg setup |
|---|---|---|---|
| `unseeded_dry` | stripped before solvation | off | OpenMM dodecahedron bulk solvation |
| `crystal_retained` | `HOH`/`WAT`/`SPC` preserved (`SPC` -> `HOH`) | off | crystal waters retained before solvation |
| `gcmc_seeded` | preserved + Loch equilibration/production + per-replicate frame selection | on | physical waters within 10 A of ligand A or B retained into `complex_receptor.pdb` |
| `gcmc_active` | preserved + Loch equilibration/production | on | refused (`NotImplementedError`: OpenFE uses NPT `HybridRepexSampler` without ghost-water masks) |

## Install

```bash
./install.sh                 # or: ./install.sh <env-name>
mamba activate csbrt
```

Conda is required because OpenFE, OpenMM, AmberTools, and `loch` are distributed through conda channels. The `csbrt` package installs with pip on top of `environment.yml`:

```bash
mamba env create -f environment.yml
mamba activate csbrt

# CUDA torch for OpenFold3 (leaves the conda CUDA 12.8 toolchain untouched)
pip install --index-url https://download.pytorch.org/whl/cu126 torch==2.7.1
pip install openfold3 pdb2pqr==3.7.1 propka==3.5.1
pip install .                # the csbrt CLI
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
2. **The structure predictor is OpenFold3, not Boltz-2.** `boltz` requires `numpy<2.0` and Chai-1 requires `numpy~=1.21`, whereas `openmm`/`mdtraj`/`loch` use numpy 2.x.

### GPU requirement (preprocess stage only)

OpenFold3's Triton triangle kernels require Ampere or newer (SM >= 8.0) for hardware bf16. On Turing (SM 7.5, e.g. RTX 2080 Ti), pass `--runner-yaml runner_turing.yml`. Loch GCMC and OpenFE FEP use OpenMM/CUDA and run on Turing.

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

## Preprocessing notes

`of3_prep.py` writes an OpenFold3 query that co-folds the receptor (with the missing loop inserted) together with the ligand, using the deposited mmCIF as an explicit template so the model reproduces the crystal conformation.

One difference from the earlier Boltz-2 version: Boltz accepted a `pocket` constraint tying the ligand to named binding residues, and OpenFold3's query schema has no equivalent. The pocket residues are still computed and reported for the record, but only the template localises the pose. Re-validate the grafted loop against the crystal before trusting downstream results when migrating from the Boltz workflow.

## Diagnostics

- **Window overlap** (`analysis.json`): near-zero adjacent-window overlap indicates missing intermediate lambda windows.
- **Cycle closure** (`fep_network_analysis.json`): standardized residuals flag edges inconsistent with closed thermodynamic cycles. Window overlap and cycle closure are internal criteria, so filtering on them is legitimate; filtering on disagreement with a reference benchmark is circular.
- **Torsional sampling** (`csbrt.torsion_diagnostics`, run automatically by the `analysis` stage): counts dihedral state transitions and flags torsions with fewer than 10 transitions.
- **Seed ledger** (`seed_ledger.jsonl`): records requested and read-back OpenMM integrator/force seeds per lambda context when `--seed` is supplied to `run_fep_leg.py`.
