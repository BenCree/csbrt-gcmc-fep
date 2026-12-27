# RTX 4090 Launch Plan — F5 (`polarizable_explicit_shell_vs_obc2_bench`)

Target nodes: RTX 4090 nodes `j0` / `j1` (via SLURM nodelist override or partition routing; verify live availability before submitting).

## Cohort & Budget Summary (Guard-8)

- **Complexes:** `94` total (`76` `water_set` complexes across 8 targets + `18` strictly deposited RCSB PDB CRY1/CRY2 entries; all 6 quarantined non-PDB structures `an139`, `an174`, `tboc`, `h08` excluded).
- **20-frame SPO-GCMC sampling:** `94 × 0.15 GPU-h = 14.10 GPU-h` (`540.0 s` per complex on 1× RTX 4090).
- **`MACE-POLAR-1M` + `UMA` explicit `6.0 Å` shell batch:** `2.30 GPU-h` (`8,280 s` total across 94 complexes; `88.085106 s` nominal per complex).
- **Total planned budget:** **`16.40 GPU-h`** (`~16.4 h` on 1× RTX 4090, `~4.1 h` on 4× RTX 4090, `~2.1 h` on 8× RTX 4090).
- **Guard-8 accounting:** `gpu_hours = wall_seconds * gres_gpu / (3600 * k_packed)` (set `k_packed` to actual concurrent complexes per GPU when packing).

## Pre-Flight Verification (CPU)

Run before submitting any GPU work:

```bash
cd experiments/free-energy/polarizable_explicit_shell_vs_obc2_bench
python3 -m claimcheck.validate . --check
snakemake -n && snakemake -c1
python3 -m claimcheck.scrutiny . --check
python3 -m claimcheck.grading . --check
pytest -q tests
```

## Submit via `jobreg.py` (RTX 4090 `j0`/`j1`)

Create the site-specific sbatch wrapper `cluster/run_f5_explicit_shell_4090.sbatch` on the cluster pointing at `data/waterset_76_shells.csv` and `data/cry_18_shells.csv` (with `--nodelist=j0,j1` and `--gres=gpu:rtx4090:1` or array width 4/8), then submit strictly through `jobreg.py`:

```bash
python3 /home/ben/code/claimcheck/jobreg.py submit \
  cluster/run_f5_explicit_shell_4090.sbatch \
  --sbatch-arg "--nodelist=j0,j1" \
  --sbatch-arg "--gres=gpu:rtx4090:1" \
  --question "Does 20-frame SPO-GCMC explicit 6.0 A hydration-shell MACE-POLAR-1M and UMA cluster subtraction improve Spearman rank correlation and lower MAE versus single-frame continuum OBC2 across 76 water_set complexes while resolving three-body delta3 on 18 deposited CRY1/CRY2 PDBs?" \
  --expect "data/waterset_76_postgpu_scores.csv" \
  --expect "data/cry_18_postgpu_threebody.csv" \
  --expect "results/f5_shells/*.receipt.json" \
  --check "python3 -m pytest -q tests/test_explicit_shell_bench.py && python3 -c \"import csv; assert len(list(csv.DictReader(open('data/waterset_76_postgpu_scores.csv'))))==76 and len(list(csv.DictReader(open('data/cry_18_postgpu_threebody.csv'))))==18\""
```

## Early Liveness Check (`launchcheck` 60 s after launch)

Replace `<SLURM_JOB_ID>` and `<LOG_FILE>` with the ID/log returned by `jobreg.py submit`:

```bash
python3 -m claimcheck.launchcheck \
  --slurm <SLURM_JOB_ID> \
  --log <LOG_FILE> \
  --after 60 \
  --early "results/f5_shells/*.started" \
  --expect "data/waterset_76_postgpu_scores.csv" \
  --expect "data/cry_18_postgpu_threebody.csv" \
  --min-files 1
```

## Wall-Time Estimates

| Allocation | Nodes | Estimated Wall Time | Total Budget |
| --- | --- | --- | --- |
| 1× RTX 4090 | `j0` or `j1` | `~16.4 h` | `16.40 GPU-h` |
| 4× RTX 4090 | `j0`/`j1` | `~4.1 h` | `16.40 GPU-h` |
| 8× RTX 4090 | `j0`+`j1` | `~2.1 h` | `16.40 GPU-h` |

## Post-Run Reconciliation

1. Verify `Guard-8` GPU-hours from raw receipts (`wall_seconds * gres_gpu / (3600 * k_packed)`).
2. Confirm 500 Å vs 505 Å asymptotic cutoff leak checks pass within tolerance before evaluating cluster subtraction.
3. Promote the pre-registered `explicit_shell_f5` claims from `context.pending.toml` into `context.toml` without modifying thresholds, then re-run `snakemake -c1` and all five verification gates.
