# Reconciled GPU Compute Cost Across `cry1_cry2_water_lead_paper` Stages

- **System and cohort**: All `11` GPU-executing stages among the `17` upstream experiments referenced by `cry1_cry2_water_lead_paper` (`952` completed GPU tasks; `6` remaining upstream directories are CPU-only analytical or post-processing workflows at `0.00 GPU-h`).
- **What one bar represents**: Horizontal bars plot total reconciled GPU-hours (`wall_seconds * gres_gpu / 3600`) per upstream experiment directory without cross-target averaging.
- **Series definitions**: Blue bars show completed dataset runs reported in the manuscript (`2719.87 GPU-h` total); orange bars show total SLURM GPU wall-clock hours including retries and superseded pre-patch attempts (`2907.98 GPU-h` total).
- **Error bars**: Exact deterministic wall-clock sums over verified task receipts and SLURM `sacct` records (no resampled error bars on deterministic accounting totals).
