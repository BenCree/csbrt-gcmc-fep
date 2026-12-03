# csbrt-gcmc-fep
Workflow for automated water network GCMC and FEP

## Layout

| Directory | What it is |
| --- | --- |
| [`csbrt/`](csbrt/) | **Unified package.** The whole workflow behind one driver and one conda environment: OpenFold3 loop modelling -> graft -> protonation -> ligand prep -> Loch GCMC -> SOMD2 relative FEP -> analysis. Run end-to-end or stage by stage. Also holds the Slurm wrappers for cluster use and the Grand Canonical Integration (GCI) tooling. The former `loch_fep_pipeline/` tree was folded in here; its last state is preserved on the `legacy/loch-fep-pipeline` branch. |
| [`protein_prep/`](protein_prep/) | Receptor preparation for CRY1 (7DLI). The original **Boltz-2** loop-modelling + OpenFE MD workflow ([`README.md`](protein_prep/README.md)), plus an **OpenFold3** fork of the same steps ([`README-openfold3.md`](protein_prep/README-openfold3.md)) for the unified environment. |
| [`benchmarks/`](benchmarks/README.md) | **Mamba-first GPU workstation setup & ClaimCheck water-network benchmarks.** Turnkey setup (`setup_workstation.sh`) and runner (`run_workstation_benchmarks.sh`) across **BPTI `5PTI`**, **HEWL `2VB1`**, **MUP-I `1MUP`**, **EV-A71 `x7259a`**, **CRY1 `7DLI`**, and **Ross 2017 GCI** (results in [`docs/benchmarks/`](docs/benchmarks/known_water_network_benchmarks_static_preflight.md)). |
| [`docs/`](docs/) | Reports and runbooks: [`docs/claimcheck_benchmark_and_campaign_plan.md`](docs/claimcheck_benchmark_and_campaign_plan.md) (pre-registered ClaimCheck `CC-01..CC-10` benchmark & large-run campaign manual), the GCI port and its results (`.tex`/`.pdf`), `paper/` (the manuscript draft, see [`docs/paper/NOTES.md`](docs/paper/NOTES.md)), and [`docs/research/`](docs/research/README.md) (simulation ledger, hydration-network literature & quotes, GCMC failure-mode review, CRY1 blueprints, and [`06_complete_bibliography_of_searched_papers.md`](docs/research/06_complete_bibliography_of_searched_papers.md)). |
| [`handover/`](handover/) | Nine executed notebooks reproducing the CRY1/AN139 and EV-A71 Loch GCMC and relative-FEP work, plus `HPC_INSTRUCTIONS.md`. See [`handover/README.md`](handover/README.md). |
| [`ev71_gcmc_validation_data/`](ev71_gcmc_validation_data/) | EV71 GCMC validation study: reports, figures, and the scripts that generated them. |

## Quick start (unified package)

```bash
cd csbrt
./install.sh                 # conda env + pip layer + the csbrt CLI
mamba activate csbrt

cp config.example.yaml run.yaml    # edit paths, ligand, loop, pH
csbrt --all --config run.yaml      # or: csbrt --from equilibrate --through gcmc
```

See [`csbrt/README.md`](csbrt/README.md) for stage contracts, the environment
constraints (why conda is mandatory, why the CUDA toolchain is pinned whole, why
the predictor is OpenFold3), and the diagnostics worth running.

## Two structure-prediction tracks

`protein_prep/` keeps both, and neither replaces the other: Boltz-2 pins
`numpy<2.0`, which is incompatible with the numpy 2.x sire/somd2/loch stack, so the
Boltz track runs in its own environments while the OpenFold3 fork is what the
unified `csbrt` environment uses. See
[`protein_prep/README-openfold3.md`](protein_prep/README-openfold3.md) for the
step mapping and the caveats when switching.

## Status and next phase

- **Built and run:** the full pipeline; the EV71 hydration-site study (32 ligands x 6 replicas); the GCI port
  (36-window preliminary titration); a 44-edge paired GCMC on/off FEP A/B, which found **no improvement**
  (the on-minus-off change tracks the seed spread; MBAR errors are about 5x too small).
- **Next:** the hyperparameter sweep in [`docs/hparam_sweep_handoff.md`](docs/hparam_sweep_handoff.md): first reduce
  seed noise with no GCMC (REX, `num_lambda`), then tune GCMC only if the baseline is quieter.
- **Read before running any FEP:** pre-fix FEP runs placed the free-leg ligand in the wrong frame and raised no
  error. The fix (`prepare_fep.py`, one merge per leg, `frame_check` recorded in
  `fep_preparation.complete.json`) is on this branch but **not on `main`**. See `handover/HPC_INSTRUCTIONS.md`.
