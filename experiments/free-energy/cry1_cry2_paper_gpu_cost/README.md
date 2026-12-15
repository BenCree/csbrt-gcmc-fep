# Reconciled GPU-Hour Accounting for `cry1_cry2_water_lead_paper` (`cry1_cry2_paper_gpu_cost`)

Directory: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_paper_gpu_cost`

## Six-Line Pre-Run Lab-Book Entry

1. **Question**: What is the reconciled GPU-hour cost across all `17` upstream experiments in `cry1_cry2_water_lead_paper`, separating completed dataset runs from total SLURM attempts?
2. **Files, rows, and independent units**: Inputs read `17` upstream experiment receipt trees and `data/raw_sacct_thira.psv`; outputs score `17` upstream experiments (`experiment_id`) and individual completed GPU tasks (`task_uid`).
3. **Method and choices**: Each task computes `gpu_hours = wall_seconds * gres_gpu / 3600`, separating paper-reported completed runs from retried SLURM attempts and background exploratory series.
4. **Controls**: Task-count Spearman standard (`COST_STD1`), dual-aggregation Pearson known answer (`COST_KA1`), eight planted `ns`-as-hours corruptions (`COST_FT1`), and permuted stage-cost control (`COST_RC1`).
5. **Units**: `gpu_hours` (`GPU-h`) measures elapsed wall-clock hours multiplied by physical GPUs allocated, averaged or summed over `experiment_id`.
6. **Cost**: Local CPU receipt reconciliation and Claimcheck adjudication in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_paper_gpu_cost` take under `30` seconds (`0.00 GPU-h`).
