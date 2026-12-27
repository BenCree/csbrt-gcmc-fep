# RTX 4090 Launch Runbook — Experiment F4 (`gci_flexible_pocket_and_480cyc_closure`)

Empirical packed RTX 4090 rates (do NOT substitute H100/A100 numbers):

| Arm | Manifest | Tasks | Packing | Rate (GPU-h/task) | Total GPU-h | 1x 4090 | 4x 4090 | 8x 4090 |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| **Arm 4B** (CRY1 `Trp399` + CRY2 `Trp417` flex vs rigid, 44-win x 100-cyc) | `data/cry1_flex_16.csv`, `data/cry2_flex_16.csv` | 32 | `k = 6` (`arm4b_p0..p4` full 6, `arm4b_p5` tail 2) | 2.15 | **68.80** | ~2.9 d | ~17.2 h | ~8.6 h |
| **Arm 4A** (EV-A71 `HS001` + CRY1 `7DLI` + CRY2 `7V8Z` wet/dry, 44-win x 480-cyc SPO-GCMC) | `data/hyst_480cyc_32.csv` | 32 | `k = 4` (`arm4a_p0..p7` full 4) | 5.00 | **160.00** | ~6.7 d | ~1.7 d | ~20.0 h |
| **Total F4** | | **64** | | | **228.80** | **~9.5 d** | **~2.4 d** | **~28.6 h** |

Pre-flight prerequisites before running any GPU job:
- Confirm all 6 staged CSVs and `results/claims.json` exist via `snakemake -c1`.
- Confirm `python3 -m claimcheck.validate . --check` exits 0 with zero errors or warnings.
- Stage `cluster/run_arm4b_pack.sbatch` and `cluster/run_arm4a_pack.sbatch` from the canonical runner tree on the cluster host; never use inline `--wrap`.

## 1. Arm 4B — Flexible-Sidechain `Trp399/Trp417` vs Rigid-Pocket (`68.80 GPU-h`)

Submit the 32-task `k = 6` packed active-wall GCI REX array (6 packs: `0..5`):

```bash
python3 /home/ben/code/claimcheck/jobreg.py submit cluster/run_arm4b_pack.sbatch \
  --sbatch-arg='--array=0-5' \
  --sbatch-arg='--gres=gpu:rtx4090:1' \
  --sbatch-arg='--cpus-per-task=6' \
  --sbatch-arg='--time=16:00:00' \
  --env='MANIFEST=data/cry1_flex_16.csv,data/cry2_flex_16.csv' \
  --env='K_PACKED=6' \
  --env='NUM_WINDOWS=44' \
  --env='CYCLES=100' \
  --expect '/work/ben/gci_f4/arm4b/receipts/*.receipt.json' \
  --check 'python3 scripts/stage_controls.py --zip ../../../deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip --ev71-meta ../ev71_gci_titration_pilot/data/mapped_centre.json --out-bad data/planted_gci_bad_8.csv --out-clean data/clean_gci_fixtures_8.csv --out-offset data/wall_offset_ka_8.csv' \
  --question 'F4 Arm 4B: does releasing Trp399/Trp417 (k_Trp=0) shift 44-win x 100-cyc active-wall GCI free energies or site rankings vs rigid pocket?'
```

One-minute liveness check (replace `<JOBID>` with the SLURM ID printed by `jobreg.py submit`):

```bash
python3 -m claimcheck.launchcheck \
  --host thira \
  --slurm <JOBID> \
  --after 60 \
  --early '/work/ben/gci_f4/arm4b/logs/pack_0.started' \
  --expect '/work/ben/gci_f4/arm4b/receipts/*.receipt.json' \
  --min-files 32
```

## 2. Arm 4A — Bidirectional `480-cyc` SPO-GCMC Hysteresis Closure (`160.00 GPU-h`)

Submit the 32-task `k = 4` packed wet/dry SPO-GCMC array (8 packs: `0..7`):

```bash
python3 /home/ben/code/claimcheck/jobreg.py submit cluster/run_arm4a_pack.sbatch \
  --sbatch-arg='--array=0-7' \
  --sbatch-arg='--gres=gpu:rtx4090:1' \
  --sbatch-arg='--cpus-per-task=4' \
  --sbatch-arg='--time=24:00:00' \
  --env='MANIFEST=data/hyst_480cyc_32.csv' \
  --env='K_PACKED=4' \
  --env='NUM_WINDOWS=44' \
  --env='CYCLES=480' \
  --env='PROTOCOL=SPO-GCMC' \
  --expect '/work/ben/gci_f4/arm4a/receipts/*.receipt.json' \
  --check 'python3 scripts/stage_controls.py --zip ../../../deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip --ev71-meta ../ev71_gci_titration_pilot/data/mapped_centre.json --out-bad data/planted_gci_bad_8.csv --out-clean data/clean_gci_fixtures_8.csv --out-offset data/wall_offset_ka_8.csv' \
  --question 'F4 Arm 4A: does scaling SPO-GCMC to 44-win x 480-cyc close wet-minus-dry hysteresis within [-0.5, 0.5] kcal/mol with low-B leak < 0.10 waters?'
```

One-minute liveness check (replace `<JOBID>` with the SLURM ID printed by `jobreg.py submit`):

```bash
python3 -m claimcheck.launchcheck \
  --host thira \
  --slurm <JOBID> \
  --after 60 \
  --early '/work/ben/gci_f4/arm4a/logs/pack_0.started' \
  --expect '/work/ben/gci_f4/arm4a/receipts/*.receipt.json' \
  --min-files 32
```

## 3. Guard-8 Cost Reconciliation & Post-GPU Promotion

After receipts arrive, verify `abs(gpu_hours - wall_seconds * gres_gpu / (3600 * k_packed)) < 1e-6` for all 64 tasks, verify `launchcheck` exit status, and only then promote `context.pending.toml` (`family = "gci_f4"`) into `context.toml` and re-run `snakemake -c1`.
