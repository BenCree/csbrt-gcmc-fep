# csbrt-gcmc-fep
Workflow for automated water network GCMC and FEP, licensed under the MIT License ([LICENSE](LICENSE)).

## Layout

| Directory | What it is |
| --- | --- |
| [`csbrt/`](csbrt/) | Unified package: OpenFold3 loop modelling, target-agnostic system preparation (`prepare_system.py`), OpenFE `.graphml` network parsing (`openfe_network.py`), Loch GCMC equilibration and production, deterministic OpenMM RNG seeding (`seeding.py`), OpenFE `RelativeHybridTopologyProtocol` RBFE (`prepare_fep.py`, `run_fep_leg.py`, `analyse_fep.py`), and network analysis. Run end-to-end or stage by stage. Also holds the Slurm wrappers and Grand Canonical Integration (GCI) tooling. |
| [`protein_prep/`](protein_prep/) | Receptor preparation for CRY1 (7DLI): the Boltz-2 loop-modelling + OpenFE MD workflow ([`README.md`](protein_prep/README.md)), and the OpenFold3 workflow ([`README-openfold3.md`](protein_prep/README-openfold3.md)). |
| [`ev71_gcmc_validation_data/`](ev71_gcmc_validation_data/) | EV71 GCMC validation study: reports, figures, and generator scripts. |
| [`docs/`](docs/) | Protocol diagnostics, literature targets, and reconciled GPU cost records. |

## Quick start (unified package)

```bash
cd csbrt
./install.sh                 # conda env + pip layer + the csbrt CLI
mamba activate csbrt

cp config.example.yaml run.yaml    # edit paths, ligand, water_mode, pH
csbrt --all --config run.yaml      # or: csbrt --from equilibrate --through gcmc
```

See [`csbrt/README.md`](csbrt/README.md) for stage contracts, the three OpenFE-supported `water_mode` protocols (`unseeded_dry`, `crystal_retained`, `gcmc_seeded`), the explicit `gcmc_active` refusal in OpenFE mode, environment constraints, and diagnostics.

## Two structure-prediction tracks

`protein_prep/` keeps both tracks: Boltz-2 pins `numpy<2.0`, whereas the `sire`/`loch`/OpenMM/MDTraj stack uses numpy 2.x, so the Boltz track runs in its own environments while the OpenFold3 track runs inside the unified `csbrt` environment. See [`protein_prep/README-openfold3.md`](protein_prep/README-openfold3.md) for the step mapping and caveats.
