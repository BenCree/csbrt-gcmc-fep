# RTX 4090 Launch Runbook: F3 Interleaved Masked Active-Wall SPO-GCMC + Adaptive OpenFE 1.10.0 HREX

This runbook documents the staged GPU submission commands for **F3** (`openfe_interleaved_spo_rbfe`): masked active-wall `SPO-GCMC` interleaved inside `OpenFE 1.10.0` HREX lambda windows with adaptive lambda placement targeting `BP4 >= 0.30` adjacent swap acceptance.

> **Status:** Pre-GPU staged manifests and interface contracts verified only. No GPU jobs have been submitted from this sandbox and no RBFE ΔΔG values exist yet.

## Empirical RTX 4090 Cost Basis (Guard-8 Reconciled)

Derived from the `j0`/`j1` `fep_ab` active-GCMC on/off wall-clock ratio (`9,855 s / 4,218 s = 2.34x`) on RTX 4090:

| Stage | Target / System | Edges | Replicates | Tasks | `2.5 ns/win` (`4.00 GPU-h/task`) | `5.0 ns/win` (`8.00 GPU-h/task`) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Stage 3A | Hsp90 `3RLP` (all 13 real edges; `W903` tracked on `cmpd_13 -> cmpd_17`; `22` initial windows on `cmpd_9 -> cmpd_7` and `cmpd_9 -> cmpd_8`) | 13 | 3 | 39 | `156.0 GPU-h` | `312.0 GPU-h` |
| Stage 3B (CRY1) | Prospective `CRY1` star map around `KL001` (`cry1_7dli`, neutral `chg_diff = 0`, strictly PDB-only) | 8 | 3 | 24 | `96.0 GPU-h` | `192.0 GPU-h` |
| Stage 3B (CRY2) | Prospective `CRY2` star map around `SHP656` (`cry2_7v8z` / `cry2_7ej9`, neutral `chg_diff = 0`, strictly PDB-only) | 8 | 3 | 24 | `96.0 GPU-h` | `192.0 GPU-h` |
| **Stage 3B total** | **CRY1 + CRY2 dual-isoform star map** | **16** | **3** | **48** | **`192.0 GPU-h`** | **`384.0 GPU-h`** |
| **Combined** | **Stage 3A + Stage 3B** | **29** | **3** | **87** | **`348.0 GPU-h`** | **`696.0 GPU-h`** |

*Note on ring-breaking headroom:* The two ring-breaking Hsp90 edges (`cmpd_9 -> cmpd_7`, `cmpd_9 -> cmpd_8`, 6 of 39 tasks) initialize at `22` lambda windows rather than `11`; reserve additional wall-clock margin above the uniform `4.00 GPU-h/task` baseline if adaptive window bisection does not stay within `22` windows.

## Pre-Submission Gate

Run locally before any cluster submission:

```bash
cd /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/openfe_interleaved_spo_rbfe
snakemake -n && snakemake -c1
python3 -m claimcheck.validate . --check
python3 -m claimcheck.scrutiny . --check
python3 -m claimcheck.grading .
python3 /home/ben/code/claimcheck/check_bestpractices.py --paper multi_agent_research --root .
pytest -q tests
```

## Stage 3A Submission: Hsp90 `3RLP` (39 Tasks)

Staged manifest: `data/hsp90_39_tasks.csv` (39 tasks = 13 edges × 3 reps; remote work root `thira:/work/ben/openfe_interleaved_spo_rbfe/stage3a_hsp90`).

```bash
# Submit Stage 3A (2.5 ns/window pilot = 156.0 GPU-h; switch PROD_NS=5.0 for 312.0 GPU-h)
/home/ben/miniforge3/envs/al_mace/bin/python /home/ben/code/al_mace/jobreg.py submit \
  /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/openfe_interleaved_spo_rbfe/cluster/stage3a_hsp90_spo_hrex.sbatch \
  --resume \
  --sbatch-arg=--array=0-38%8 \
  --sbatch-arg=--export=ALL,PROD_NS=2.5,TARGET_BP4=0.30,MASKED_ACTIVE_WALL=1 \
  --remote-script /work/ben/openfe_interleaved_spo_rbfe/stage3a_hsp90_spo_hrex.sbatch \
  --question "Stage 3A F3 masked active-wall SPO-GCMC interleaved inside OpenFE 1.10.0 HREX on all 13 Hsp90 3RLP edges x 3 reps (2.5 ns/win = 156.0 GPU-h; W903 tracked on cmpd_13->cmpd_17)" \
  --expect "/work/ben/openfe_interleaved_spo_rbfe/stage3a_hsp90/runs/*/analysis.json" \
  --check "ssh thira 'ls -1 /work/ben/openfe_interleaved_spo_rbfe/stage3a_hsp90/runs/*/analysis.json | wc -l | grep -qx 39'"

# Mandatory 60-second launch liveness check (replace <STAGE3A_JOBID>)
python3 -m claimcheck.launchcheck \
  --host thira \
  --slurm <STAGE3A_JOBID> \
  --after 60 \
  --early '/work/ben/openfe_interleaved_spo_rbfe/stage3a_hsp90/logs/*.out' \
  --early '/work/ben/openfe_interleaved_spo_rbfe/stage3a_hsp90/runs/*/startup.receipt.json' \
  --expect '/work/ben/openfe_interleaved_spo_rbfe/stage3a_hsp90/runs/*/analysis.json' \
  --min-files 39
```

For the full `5.0 ns/window` Stage 3A run (`312.0 GPU-h`), replace `PROD_NS=2.5` with `PROD_NS=5.0` and update `--question` accordingly.

## Stage 3B Submission: Prospective CRY1 + CRY2 Star Maps (48 Tasks)

Staged manifests: `data/cry1_24_tasks.csv` (24 tasks, `KL001` hub on `cry1_7dli`) and `data/cry2_24_tasks.csv` (24 tasks, `SHP656` hub on `cry2_7v8z` / `cry2_7ej9`). Combined remote work root: `thira:/work/ben/openfe_interleaved_spo_rbfe/stage3b_cry`.

```bash
# Submit Stage 3B (2.5 ns/window = 192.0 GPU-h; switch PROD_NS=5.0 for 384.0 GPU-h)
/home/ben/miniforge3/envs/al_mace/bin/python /home/ben/code/al_mace/jobreg.py submit \
  /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/openfe_interleaved_spo_rbfe/cluster/stage3b_cry_spo_hrex.sbatch \
  --resume \
  --sbatch-arg=--array=0-47%8 \
  --sbatch-arg=--dependency=afterok:<STAGE3A_JOBID> \
  --sbatch-arg=--export=ALL,PROD_NS=2.5,TARGET_BP4=0.30,MASKED_ACTIVE_WALL=1 \
  --remote-script /work/ben/openfe_interleaved_spo_rbfe/stage3b_cry_spo_hrex.sbatch \
  --question "Stage 3B F3 prospective CRY1 (cry1_7dli, KL001) + CRY2 (cry2_7v8z/7ej9, SHP656) isoform-selectivity star map: 16 neutral PDB-only edges x 3 reps (2.5 ns/win = 192.0 GPU-h)" \
  --expect "/work/ben/openfe_interleaved_spo_rbfe/stage3b_cry/runs/*/analysis.json" \
  --check "ssh thira 'ls -1 /work/ben/openfe_interleaved_spo_rbfe/stage3b_cry/runs/*/analysis.json | wc -l | grep -qx 48'"

# Mandatory 60-second launch liveness check (replace <STAGE3B_JOBID>)
python3 -m claimcheck.launchcheck \
  --host thira \
  --slurm <STAGE3B_JOBID> \
  --after 60 \
  --early '/work/ben/openfe_interleaved_spo_rbfe/stage3b_cry/logs/*.out' \
  --early '/work/ben/openfe_interleaved_spo_rbfe/stage3b_cry/runs/*/startup.receipt.json' \
  --expect '/work/ben/openfe_interleaved_spo_rbfe/stage3b_cry/runs/*/analysis.json' \
  --min-files 48
```

For the full `5.0 ns/window` Stage 3B run (`384.0 GPU-h`), replace `PROD_NS=2.5` with `PROD_NS=5.0` and update `--question` accordingly.

## Post-GPU Promotion

Only after both `launchcheck` returns exit 0 and all 39 + 48 `analysis.json` receipts pass Guard-8 and `BP4` verification:

1. Extract post-GPU ΔΔG, `BP4` swap acceptance, and `W903` occupancy trajectories into the target CSVs named in `context.pending.toml`.
2. Promote the pre-registered claims in `context.pending.toml` (`family = "spo_hrex_f3"`) into `context.toml` without altering thresholds.
3. Re-run `snakemake -c1` and all five Claimcheck verification gates.
