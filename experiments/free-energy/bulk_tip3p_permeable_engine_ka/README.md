# Permeable Bulk TIP3P Equilibrium Density Known-Answer Test Across Three GCMC Engines (`ACT31`, `P52`)

Stage 1 builds and verifies `72` permeable bulk TIP3P grand canonical Monte Carlo tasks (`3` engines x `3` conditions x `8` seeds) on CPU and stages them to `thira:/work/ben/bulk_tip3p_permeable_engine_ka`.

## Scientific Question

Each campaign engine used excess chemical potential `-6.09 kcal/mol` and standard volume `30.345 A^3` (`0.985832 g/mL`, `70.6759` waters inside an `8.0 A` sphere of volume `2144.6606 A^3`) at `300.0 K`, although those constants were originally calibrated at `298 K` with a `12.0 A` switched cutoff. This experiment tests each engine configuration separately on an unrestrained permeable `8.0 A` sphere centered at `(15.0, 15.0, 15.0) A` inside a `30.0 x 30.0 x 30.0 A` periodic TIP3P water box (`220` ghost waters):

1. `loch_12a_switch`: `loch` `2026.1.0` (`GCMCSampler` with `attach_n0_hastings_symmetry_wrapper` enabled, `300.0 K`, PME, `12.0 A` cutoff, `10.0` to `12.0 A` force switch, no dispersion correction, `EwaldErrorTolerance = 5e-4`).
2. `grand_10a_dispon`: `grand` `1.1.0` (`StandardGCMCSphereSampler`, `300.0 K`, PME, `10.0 A` cutoff, no switching function, analytical long-range LJ dispersion correction explicitly enabled on `sampler.custom_nb_force`, `EwaldErrorTolerance = 5e-4`).
3. `loch_7p5a_somd2`: `loch` `2026.1.0` (`GCMCSampler` with `attach_n0_hastings_symmetry_wrapper` enabled, `300.0 K`, PME, SOMD2 `7.5 A` cutoff, no switching function, no dispersion correction, `EwaldErrorTolerance = 5e-4`).

Every engine runs `8` paired seeds (`seed_00` through `seed_07`) across three conditions (`24` runs per engine, `72` runs total) and is scored per engine without averaging across engines:

- `empty_eq`: `-6.09 kcal/mol`, `0` active waters inside `8.0 A` at `t = 0` (`818` active outer bulk waters).
- `overfilled_eq`: `-6.09 kcal/mol`, `111` active energy-minimized TIP3P waters inside `8.0 A` at `t = 0` (`1.5482 g/mL`, minimum `O-O` distance `2.5991 A`, `928` total waters).
- `failing_twin_m5p5`: `-5.50 kcal/mol` (`+0.59 kcal/mol` shift), started from the equilibrated `887`-water bulk box (`69` active waters inside `8.0 A`, minimum `O-O` distance `2.4676 A`).

## Authorized Rule 6 Defaults

| Parameter | Value | Reason |
|---|---|---|
| Accepted-exchange floor | `accepted_moves_total >= 50` | Refuses exchange-starved trajectories in `cluster/check_bulk_engine_ka.py`. |
| Ghost reservoir | `num_ghost_waters = 220` (`minimum_ghost_pool >= 20`) | Keeps over `130` inactive ghosts even after `+71` (`empty_eq`) or `+80` (`failing_twin_m5p5`) net insertions. |
| Equilibrium bulk density band | `[0.9558, 1.0158] g/mL` | `0.985832 +- 0.0300 g/mL` (`+-3.04%`) over `8` independent seeds per engine. |
| Start-state closure band | `[-0.0300, 0.0300] g/mL` | Paired `overfilled_eq` minus `empty_eq` mean density difference over `8` seeds per engine. |
| `grand` 1.1.0 dispersion fix | `sampler.custom_nb_force.setUseLongRangeCorrection(True)` | Repairs `grand/samplers.py:183-184`, where `nonbonded_force.setUseDispersionCorrection(False)` precedes `custom_sterics.setUseLongRangeCorrection(...)`. |
| GPU array packing | `18` packs x `K = 4` workers/GPU (`--array=0-17`) | Requests `--cpus-per-task=4 --gres=gpu:1` with `OMP_NUM_THREADS=1` for `thira` SLURM fair-share efficiency. |

## Workflow Commands

1. Dry-run and execute Stage 1 on `paros` CPU:
   - `/home/ben/miniforge3/envs/snakemake/bin/snakemake -n stage_only`
   - `/home/ben/miniforge3/envs/snakemake/bin/snakemake -c2 stage_only`
2. Cluster submission and launch-check commands on `thira` (held for coordinator):
   - `python /home/ben/code/al_mace/jobreg.py submit /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/bulk_tip3p_permeable_engine_ka/cluster/bulk_engine_ka_k4_thira.sbatch --remote-script /work/ben/bulk_tip3p_permeable_engine_ka/cluster/bulk_engine_ka_k4_thira.sbatch --sbatch-arg=--array=0-17 --expect '/work/ben/bulk_tip3p_permeable_engine_ka/data/receipts/task_*.receipt.json' --check '/home/aldo/miniforge3/envs/cry-loch-babel/bin/python /work/ben/bulk_tip3p_permeable_engine_ka/cluster/check_bulk_engine_ka.py --glob "/work/ben/bulk_tip3p_permeable_engine_ka/data/receipts/task_*.receipt.json" --min-count 72 --tasks-tsv /work/ben/bulk_tip3p_permeable_engine_ka/cluster/bulk_engine_ka_72_tasks.tsv --verify-run-dir' --question 'P52 ACT31 permeable bulk TIP3P 8 A equilibrium density known-answer test across loch_12a_switch, grand_10a_dispon, and loch_7p5a_somd2'`
   - `PYTHONPATH=/home/ben/code/claimcheck /home/ben/miniforge3/envs/claimcheck-public-test/bin/python -m claimcheck.launchcheck --host thira --slurm <JOB_ID> --min-files 72 --expect '/work/ben/bulk_tip3p_permeable_engine_ka/data/receipts/task_*.receipt.json' --early '/work/ben/bulk_tip3p_permeable_engine_ka/logs/worker_task_*.log'`
3. Post-GPU Stage 2 promotion and adjudication:
   - Append `context.pending.toml` into `context.toml`, run `/home/ben/miniforge3/envs/snakemake/bin/snakemake -n all`, then run `/home/ben/miniforge3/envs/snakemake/bin/snakemake -c2 all`.
