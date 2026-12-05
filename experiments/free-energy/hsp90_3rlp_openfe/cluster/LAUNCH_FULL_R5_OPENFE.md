# Stage-2 Full Campaign Launch Runbook: hsp90_kung (3RLP, 13 Edges x R=5 x 3 OpenFE Modes)

Stage 2 scales the validated OpenFE `RelativeHybridTopologyProtocol` (`openfe_full_settings.yaml`: `1.0 ns` equilibration + `5.0 ns` production per window, `11` lambda windows unless increased on ring-breaking edges, `swap-all` HREX, `4.0 fs` HMR at `3.0 amu`, `>= 1.5 nm` solvent-leg padding, `1.0 nm` complex-leg padding) across all `13` OpenFE edges of `hsp90_kung`, `R = 5` seeded replicates with independent calibrated S0 frames, and all `3` OpenFE hydration modes (`unseeded_dry`, `crystal_retained`, `gcmc_seeded`: `195` RBFE tasks + `55` S0 GCMC runs).

## Stage-1 Empirical Findings and Open Decision Before Stage 2

- **Calibrated S0 GCMC exchange (`128107_0..7`, `8` runs at `2,000` attempts/cycle, `0.2 ps` cadence, `0.5 ns`)**: `W10` mean accepted transitions = `469.625` (`95% CI [427.375, 508.625]` over `8` `s0_run_id`s, `/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_openfe/data/s0_calibration.csv`); `W11` `8 / 8` runs exceeded `50` transitions (`373` to `552` moves, `0` ghost waters left).
- **Stage-1 OpenFE acceptance (`128315_0..8`, `9` tasks at `0.1 ns` equil + `0.25 ns` prod)**: `S1` `9 / 9` tasks accepted by `/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_openfe/cluster/check_hsp90_openfe_run.py` (`95% CI [0.6637, 1.0]`, exact binomial `p = 0.00391`). `O1` `8 / 9` tasks exceeded `0.03` minimum adjacent MBAR overlap (`95% CI [0.5175, 0.9972]`, `p = 0.0391`, verdict `unverifiable` over `[0.65, 1.0]`). Non-ring-breaking tasks (`tasks 3..8`) achieved `0.0685` to `0.1509`; `cmpd 9 -> cmpd 7` achieved `0.1181` (`unseeded_dry`) and `0.0306` (`crystal_retained`), whereas `gcmc_seeded` (`task 2`) recorded `bound_adj_overlap_min = 0.014485` (with `ddG = -1.5379 +/- 1.3839 kcal/mol` vs experimental `-1.49 kcal/mol`).
- **Owner decision required before Stage-2 submission**: Decide whether the `2` ring-breaking edges (`cmpd 9 -> cmpd 7` and `cmpd 9 -> cmpd 8`, `30` of `195` tasks) keep `11` lambda windows (`openfe_full_settings.yaml`) or increase to `15` or `22` lambda windows before running the `5.0 ns`/window campaign. Also decide whether to promote `/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_openfe/context.pending.toml` (`H1` to `H5`, `P_pool_check`, `P_pool_se`, `KA3`, `STD`, `RC_full`) into `context.toml` prior to pulling Stage-2 outputs.

## Measured Stage-1 GPU Accounting and Stage-2 Extrapolation

Computed strictly from `thira` SLURM `sacct` `Elapsed` and `AllocTRES` (`gres/gpu=1` on `l0`):

- **Stage-1 S0 (`128107_0..7`, `8` runs)**: observed `Elapsed` `601 s` to `666 s` (`5,049 s` total = `1.4025 GPU-h`; mean `631.1 s` = `0.1753 GPU-h/run`).
- **Stage-1 OpenFE Slice (`128315_0..8`, `9` tasks, `0.35 ns/window` total MD)**: observed `Elapsed` `1,024 s` to `1,259 s` (`10,918 s` total = `3.0328 GPU-h`; mean `1,213.1 s` = `0.3370 GPU-h/task`).
- **Stage-2 S0 (`55` runs, `11` ligands x `R = 5`)**: `55 * 0.1753 = 9.64 GPU-h` (`9.18` to `10.18 GPU-h`, ~`1.2` to `1.3 h` wall clock on `8` RTX 4000 Ada GPUs).
- **Stage-2 OpenFE (`195` tasks, `6.0 ns/window` total MD = `17.143x` Stage-1 MD)**: subtracting ~`90 s` fixed setup/serialization overhead per task gives ~`5.37 GPU-h/task` (`4.54` to `5.99 GPU-h/task` uncertainty band). Total at `11` lambda windows = **`1,047` to `1,170 GPU-h`** (~`5.5` to `6.1 days` at `%8` concurrency across `8` idle GPUs on `k0,k1,k2,l0`). Increasing the `30` ring-breaking tasks to `22` windows adds ~`162` to `180 GPU-h` (~`+0.9 days` wall clock).

## Stage-2 Owner-Approved Configuration and Pinned SHA256s

- **Ring-breaking lambda windows**: Owner approved `22` lambda windows (`openfe_full_rb22_settings.yaml`) on the `2` ring-breaking edges (`cmpd 9 -> cmpd 8` and `cmpd 9 -> cmpd 7`, `allow_ring_breaking == 1`, `30` tasks in `data/manifests/full_195_tasks.tsv`). The remaining `11` non-ring-breaking edges (`allow_ring_breaking == 0`, `165` tasks) use `11` lambda windows (`openfe_full_settings.yaml`).
- **Pinned file SHA256s**:
  - `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/cluster/configs/openfe_full_settings.yaml`: `0b351411582f73fcc5b972966fd6a5863f0cfd84626ffb4f5073a799b1cf2024`
  - `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/cluster/configs/openfe_full_rb22_settings.yaml`: `b141afe48d30b03f42199ba4ea76c27602f27c6071f310a555183ee176755343`
  - `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/context.pending.toml`: `424cef5bd9f6477791ef472a6365811350713969a6ff1f25665a4f249ce80442`

## Ready-to-Paste Stage-2 Submission Commands

Inputs: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/data/manifests/prep_11_ligands.tsv`, `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/data/manifests/s0_55_runs.tsv`, `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/data/manifests/full_195_tasks.tsv`, `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/cluster/configs/openfe_full_settings.yaml`, and `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/cluster/configs/openfe_full_rb22_settings.yaml`. Remote root: `thira:/work/ben/hsp90_3rlp_openfe`.

```bash
# 1. Step A: Idempotent AmberTools prep for all 11 hsp90_kung ligands (CPU-only)
/home/ben/miniforge3/envs/al_mace/bin/python /home/ben/code/al_mace/jobreg.py submit \
  /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/cluster/hsp90_openfe_prep_all.sbatch \
  --resume \
  --sbatch-arg=--array=0-10%8 \
  --remote-script /work/ben/hsp90_3rlp_openfe/hsp90_openfe_prep_all.sbatch \
  --question "Stage-2 idempotent AmberTools preparation for all 11 hsp90_kung ligands" \
  --expect "/work/ben/hsp90_3rlp_openfe/prep/*/hsp90_*_solvated.prmtop" \
  --check "ssh thira 'ls -1 /work/ben/hsp90_3rlp_openfe/prep/*/hsp90_*_solvated.prmtop | wc -l | grep -qx 11'"

# 2. Step B: 55 calibrated S0 GCMC runs (11 hsp90_kung ligands x R=5 replicates)
/home/ben/miniforge3/envs/al_mace/bin/python /home/ben/code/al_mace/jobreg.py submit \
  /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/cluster/hsp90_openfe_s0_full.sbatch \
  --sbatch-arg=--array=0-54%8 \
  --sbatch-arg=--dependency=afterok:<PREP_JOBID> \
  --remote-script /work/ben/hsp90_3rlp_openfe/hsp90_openfe_s0_full.sbatch \
  --question "Stage-2 55 S0 Loch GCMC runs (11 hsp90_kung ligands x R=5 replicates, 2,000 attempts/cycle) for gcmc_seeded OpenFE frames" \
  --expect "/work/ben/hsp90_3rlp_openfe/s0_full/*/*/prod/production.complete.json" \
  --check "ssh thira 'grep -l completed /work/ben/hsp90_3rlp_openfe/s0_full/*/*/prod/production.complete.json | wc -l | grep -qx 55'"

# 3. Step C: 195 OpenFE RelativeHybridTopologyProtocol tasks (13 edges x R=5 x 3 modes, 5.0 ns/window, 22 windows on ring-breaking edges)
/home/ben/miniforge3/envs/al_mace/bin/python /home/ben/code/al_mace/jobreg.py submit \
  /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe/cluster/hsp90_openfe_full.sbatch \
  --sbatch-arg=--array=0-194%10 \
  --sbatch-arg=--dependency=afterok:<S0_FULL_JOBID> \
  --remote-script /work/ben/hsp90_3rlp_openfe/hsp90_openfe_full.sbatch \
  --question "Stage-2 full hsp90_kung OpenFE campaign: 13 edges x R=5 replicates x 3 hydration modes at 5.0 ns/window (22 windows on 2 ring-breaking edges)" \
  --expect "/work/ben/hsp90_3rlp_openfe/runs_full/*/*/*/analysis.json" \
  --check "ssh thira '/home/ben/miniforge3/envs/openfe2/bin/python /work/ben/hsp90_3rlp_openfe/check_hsp90_openfe_run.py --root /work/ben/hsp90_3rlp_openfe --manifest /work/ben/hsp90_3rlp_openfe/manifests/full_195_tasks.tsv --runs-subdir runs_full --all'"
```
