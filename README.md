# csbrt-gcmc-fep
Workflow for automated water network GCMC and FEP, licensed under the MIT License ([LICENSE](LICENSE)).

## Layout

| Directory | What it is |
| --- | --- |
| [`csbrt/`](csbrt/) | Unified package: OpenFold3 loop modelling, target-agnostic system preparation (`prepare_system.py`), OpenFE `.graphml` network parsing (`openfe_network.py`), Loch GCMC equilibration and production, deterministic OpenMM RNG seeding (`seeding.py`), OpenFE `RelativeHybridTopologyProtocol` RBFE (`prepare_fep.py`, `run_fep_leg.py`, `analyse_fep.py`), and network analysis. Run end-to-end or stage by stage. Also holds the Slurm wrappers and Grand Canonical Integration (GCI) tooling. Legacy SOMD2 preparation reference code is preserved in `prepare_fep_somd2_legacy.py`. |
| [`protein_prep/`](protein_prep/) | Receptor preparation for CRY1 (7DLI): the Boltz-2 loop-modelling + OpenFE MD workflow ([`README.md`](protein_prep/README.md)), and the OpenFold3 workflow ([`README-openfold3.md`](protein_prep/README-openfold3.md)). |
| [`benchmarks/`](benchmarks/README.md) | Mamba-first GPU workstation setup and ClaimCheck water-network benchmarks (`setup_workstation.sh`, `run_workstation_benchmarks.sh`) across BPTI (`5PTI`), HEWL (`2VB1`), MUP-I (`1MUP`), EV-A71 (`x7259a`), CRY1 (`7DLI`), and Ross 2017 GCI (results in [`docs/benchmarks/`](docs/benchmarks/known_water_network_benchmarks_static_preflight.md)). |
| [`ev71_gcmc_validation_data/`](ev71_gcmc_validation_data/) | EV71 GCMC validation study: reports, figures, and generator scripts. |
| [`docs/`](docs/) | Protocol diagnostics, literature targets, reconciled GPU cost records, [`docs/claimcheck_benchmark_and_campaign_plan.md`](docs/claimcheck_benchmark_and_campaign_plan.md), GCI reports (`.tex`/`.pdf`), [`docs/paper/`](docs/paper/NOTES.md), and [`docs/research/`](docs/research/README.md). |
| [`handover/`](handover/) | Nine executed notebooks reproducing the CRY1/AN139 and EV-A71 Loch GCMC and relative-FEP work, plus `HPC_INSTRUCTIONS.md`. See [`handover/README.md`](handover/README.md). |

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

## Status and next phase

- **Built and run:** the full pipeline; the EV71 hydration-site study (32 ligands x 6 replicas); the GCI port (36-window preliminary titration, plus adjacent-B Metropolis replica exchange in `gci_rex.py` aligned to 300 K); and a 44-edge paired GCMC on/off FEP A/B under the legacy SOMD2 runner, which found no improvement (the on-minus-off change tracks the seed spread; MBAR errors are about 5x too small).
- **Next:** the hyperparameter sweep in [`docs/hparam_sweep_handoff.md`](docs/hparam_sweep_handoff.md): first reduce seed noise with no GCMC (REX, `num_lambda`), then tune GCMC only if the baseline is quieter.
- **Canonical RBFE protocol:** `main` uses OpenFE `RelativeHybridTopologyProtocol` (`prepare_fep.py`, `run_fep_leg.py`, `analyse_fep.py`) with >= 1.5 nm free-leg solvent padding and `frame_check` verification; the legacy SOMD2 one-merge-per-leg `prepare_fep.py` variant referenced in `handover/` is preserved as [`csbrt/src/csbrt/prepare_fep_somd2_legacy.py`](csbrt/src/csbrt/prepare_fep_somd2_legacy.py).
