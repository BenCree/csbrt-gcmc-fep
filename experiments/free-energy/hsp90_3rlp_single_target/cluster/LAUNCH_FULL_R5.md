# Stage-2 Full Campaign Launch Runbook: hsp90_kung (3RLP, 13 Edges x R=5 x 4 Modes)

Stage 2 scales the validated Stage-1 protocol (`2.5 ns`/window x `11` lambda windows across all `13` OpenFE edges of `hsp90_kung`, `R = 5` seeded replicates with independent S0 frames, and all `4` `water_mode`s: `unseeded_dry`, `crystal_retained`, `gcmc_seeded`, `gcmc_active`).

## Stage-1 Calibrated Protocol Settings

- **GCMC exchange calibration (`L1` + `W10`)**:
  - `L1` (`B = -28`, `0.5 ns`, `6.0 A` sphere centred on `[16.0847, 2.5863, 48.8853]`, `0.2 ps` cadence): mean pocket occupancy = `0.0004` waters (`<= 0.1` leak threshold).
  - `W10` (`mu_ex = -6.09 kcal/mol`, `0.5 ns`, `6.0 A` sphere, `0.2 ps` cadence): `50` attempts/cycle (`128017`) yielded `18` accepted transitions (`9` insertions, `9` deletions), whereas calibrated `gcmc_num_attempts = 2000` attempts/cycle (`128045`) yielded `337` accepted transitions (`>= 50` target, `mean_sphere_waters = 1.6764`). Use `gcmc_num_attempts = 2000` for Stage-2 S0 GCMC production.
- **Ring-breaking numeric hardening (`--allow-ring-breaking`)**:
  - When `allow_ring_breaking = 1` (`cmpd 9 -> cmpd 7` and `cmpd 9 -> cmpd 8`), `run_fep_leg.py --allow-ring-breaking` overrides the SOMD2 config to `timestep: 2 fs`, `hmr: false`, `h_mass_factor: 1.0`, `perturbable_constraint: none`, `equilibration_timestep: 1 fs`, `equilibration_constraints: false`, and doubled `equilibration_time` (`200 ps` on full `100 ps` base configs). This resolved the `lambda = 0.6..1.0` kinetic energy blowup cleanly across all 4 modes (`34.6-35.6 min` static, `68.2 min` `gcmc_active`).
  - **Open owner decision before Stage 2**: under `lambda_schedule: standard_morph` with `11` windows, non-ring-breaking edges (`cmpd 12 -> cmpd 10`, `cmpd 16 -> cmpd 17`) achieved `0.203-0.239` adjacent lambda overlap, whereas `cmpd 9 -> cmpd 7` had `1.5e-43` to `2.9e-48` adjacent overlap (`data/slice_runs.csv`). Decide whether to switch the 2 ring-breaking edges to `lambda_schedule: ring_break_morph` (and/or increase `num_lambda`) prior to Stage-2 launch.

## Scope and Resource Estimate (Extrapolated from Stage-1 RTX 4000 Ada Timing)

- **Inputs**: `/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_single_target/data/manifests/full_260_tasks.tsv` (`260` FEP tasks) and `/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_single_target/data/manifests/s0_55_runs.tsv` (`55` S0 GCMC runs = `11` ligands x `R = 5`).
- **Remote root**: `thira:/work/ben/hsp90_3rlp_single_target`.
- **Observed Stage-1 timing on RTX 4000 Ada**:
  - S0 equilibration (`0.1 ns` NPT + UVT) + `0.5 ns` GCMC production (`128013`): `~6 min` per ligand (`~0.1 GPU-h`).
  - Static-mode `0.25 ns`/window RBFE task (`11` lambda windows, `4 fs` HMR): `~13 min` (`~0.22 GPU-h`); `gcmc_active` `0.25 ns`/window: `~42 min` (`~0.70 GPU-h`); ring-breaking `2 fs` non-HMR `0.25 ns`/window: `~33-60 min`.
- **Stage-2 S0 GCMC equilibration + production (`55` tasks, `2000` attempts/cycle)**: ~0.35 GPU-h per S0 run = **~19 GPU-h** (~2.4 h wall time across 8 RTX 4000 Ada GPUs).
- **Stage-2 RBFE (`260` tasks at `2.5 ns`/window x `11` lambda, bound + free)**:
  - Non-ring-breaking static tasks (`165` tasks): ~1.5 GPU-h/task (~250 GPU-h); non-ring-breaking `gcmc_active` (`55` tasks): ~4.0 GPU-h/task (~220 GPU-h); ring-breaking tasks (`40` tasks, `2 fs` non-HMR): ~5.0 GPU-h/task (~200 GPU-h).
  - Total Stage-2 FEP compute across 260 tasks: **~670 to 750 GPU-h** (~3.5 to 4.0 days wall clock at `%8` concurrency across 8 idle RTX 4000 Ada GPUs).

## Ready-to-Paste Stage-2 Submission Commands (After Stage-1 Acceptance Passes)

1. Pull and verify Stage-1 `calibration` and `slice_runs` tables locally, move the Stage-1 and Stage-2 blocks from `/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_single_target/context.pending.toml` into `/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_single_target/context.toml`, and log the submission in `/home/ben/code/shared/ledger/SESSION_LOG.jsonl`.

2. Submit the Stage-2 55-task S0 GCMC array (`--array=0-54%8`) and Stage-2 260-task RBFE array (`--array=0-259%8`, dependent on Stage-1 acceptance via `check_hsp90_run.py` and S0 completion) using `jobreg.py submit`:

```bash
# Step A: Stage-2 11-ligand preparation (4 modes) and 55 S0 GCMC runs
/home/ben/miniforge3/envs/al_mace/bin/python /home/ben/code/al_mace/jobreg.py submit \
  /home/ben/code/projects/free-energy/experiments/hsp90_3rlp_single_target/cluster/hsp90_s0_full.sbatch \
  --sbatch-arg=--array=0-54%8 \
  --remote-script /work/ben/hsp90_3rlp_single_target/hsp90_s0_full.sbatch \
  --question "Stage-2 55 S0 GCMC runs (11 hsp90_kung ligands x R=5 replicates) providing distinct bound frames for gcmc_seeded" \
  --expect "/work/ben/hsp90_3rlp_single_target/s0_full/*/*/prod/production.complete.json"

# Step B: Stage-2 260-task RBFE campaign (13 edges x R=5 x 4 modes, 2.5 ns/window)
/home/ben/miniforge3/envs/al_mace/bin/python /home/ben/code/al_mace/jobreg.py submit \
  /home/ben/code/projects/free-energy/experiments/hsp90_3rlp_single_target/cluster/hsp90_full.sbatch \
  --sbatch-arg=--array=0-259%8 \
  --sbatch-arg=--dependency=afterok:<STAGE1_SLICE_JOBID>:<S0_FULL_JOBID> \
  --remote-script /work/ben/hsp90_3rlp_single_target/hsp90_full.sbatch \
  --question "Stage-2 full hsp90_kung campaign: 13 OpenFE edges x R=5 seeded replicates x 4 water_modes at 2.5 ns/window" \
  --expect "/work/ben/hsp90_3rlp_single_target/runs_full/*/*/*/analysis.json" \
  --check "ssh thira 'python3 /work/ben/hsp90_3rlp_single_target/check_hsp90_run.py --root /work/ben/hsp90_3rlp_single_target --manifest /work/ben/hsp90_3rlp_single_target/manifests/full_260_tasks.tsv --runs-subdir runs_full --all'"
```
