# Lab Book: Permeable Bulk TIP3P Equilibrium Density Known-Answer Test Across Three GCMC Engines (`ACT31`, `P52`)

## Pre-Run Entry (`2026-12-27`, Recorded Before Data Generation and Cluster Execution)

1. **Question and decisive outcomes:** Do excess chemical potential `-6.09 kcal/mol` and standard volume `30.345 A^3` reproduce bulk TIP3P water density (`0.985832 g/mL`) in an unrestrained `8.0 A` sphere at `300.0 K` across three GCMC engines, scored separately per engine, while refuting `-5.50 kcal/mol`?
2. **Exact files, rows, and independent units:** Stage 1 writes `data/staged_tasks_72.csv` (`72` rows, unit `task_uid`) and three `8`-row control tables (`check_id`, `fixture_id`); Stage 2 writes `data/gpu_task_receipts_72.csv` (`72` rows, unit `task_uid`) and three per-engine `8`-row tables (`seed_id`).
3. **Method and design choices:** Run grand canonical Monte Carlo coupled with `300.0 K` Langevin dynamics inside a permeable `8.0 A` sphere centered at `(15.0, 15.0, 15.0) A` in a `30.0 x 30.0 x 30.0 A` TIP3P box (`220` ghost waters) from empty (`0` waters), overfilled (`110` waters), and shifted-potential (`-5.50 kcal/mol`) conditions across `loch_12a_switch`, `grand_10a_dispon`, and `loch_7p5a_somd2`.
4. **Controls, named:** Stage 1 adjudicates `72` staged tasks, `8` Adams algebra checks, `8` clean and `8` corrupt receipts, and a `sign_flip_mean` random control; Stage 2 adjudicates per-engine empty-versus-overfilled closure, bulk density recovery, `-5.50 kcal/mol` failing twin and positive shift, and `sign_flip_mean` random controls over `8` paired seeds.
5. **Units and definitions:** Sphere mass density carries `g/mL` (`N * 18.01528 / (6.02214076e23 * V_sphere * 1e-24)` over post-equilibration production cycles), water count carries `waters`, chemical potential carries `kcal/mol`, radius and distances carry `A`, volume carries `A^3`, temperature carries `K`, accepted exchanges carry `moves`, and packed GPU cost carries `h`.
6. **Cost:** Stage 1 uses local CPU only (`0 GPU-h`); Stage 2 packs `72` single-core tasks at `4` workers per GPU across `18` SLURM array tasks on `thira` (`~18` to `32 GPU-h` total, reconciled from `wall_seconds * gres_gpu / (3600 * 4)`).

## Term Definitions

| Term | Physical Definition | Unit |
|---|---|---|
| `sphere_waters` | Count of interacting water oxygen atoms within `8.0 A` minimum-image distance of `(15.0, 15.0, 15.0) A`. | `waters` |
| `equilibrium_density_g_mL` | Post-equilibration mean sphere mass density computed from `mean_sphere_waters` inside `2144.6606 A^3`. | `g/mL` |
| `overfilled_minus_empty_density_g_mL` | Paired within-seed density difference between `overfilled_eq` (`110` initial waters) and `empty_eq` (`0` initial waters) at `-6.09 kcal/mol`. | `g/mL` |
| `mean_eq_density_g_mL` | Within-seed arithmetic mean of `empty_eq` and `overfilled_eq` equilibrium densities at `-6.09 kcal/mol`. | `g/mL` |
| `failing_twin_m5p5_density_g_mL` | Post-equilibration sphere density under deliberately shifted chemical potential `-5.50 kcal/mol`. | `g/mL` |
| `m5p5_minus_eq_density_g_mL` | Paired within-seed density shift between `-5.50 kcal/mol` and `-6.09 kcal/mol`. | `g/mL` |
| `accepted_moves_total` | Total accepted grand canonical water insertion plus deletion moves recorded across the run. | `moves` |
| `packed_gpu_hours` | Per-task GPU cost reconciled as `wall_seconds * gres_gpu / (3600 * k_packed)` with `k_packed = 4`. | `h` |

## Authorized Rule 6 Defaults and Physical Implications

| Decision Item | Chosen Value | Physical and Statistical Implication |
|---|---|---|
| Accepted-exchange floor per run | `accepted_moves_total >= 50` (with `minimum_ghost_pool >= 20`) | Refuses exchange-starved runs such as the historical `4`-move `grand` bulk trajectory (`SAM-2`), ensuring density reflects grand canonical exchange rather than initial packing. |
| Equilibrium bulk density band | `[0.9558, 1.0158] g/mL` (`0.985832 +- 0.0300 g/mL`, `[68.52, 72.82]` waters) | Sets a `+-3.04%` tolerance around standard TIP3P density (`30.345 A^3` per water). An engine whose `300.0 K` cutoff or dispersion setting shifts density outside `+-0.0300 g/mL` is refuted. |
| Start-state hysteresis closure band | `[-0.0300, 0.0300] g/mL` (`+-2.15` waters over `8` paired seeds) | Tests convergence from `0` initial waters (`0.0000 g/mL`) and `110` initial waters (`1.5342 g/mL`) independently of the absolute target density value. |
| Overfilled initial state construction | `>= 110` waters inside `8.0 A` (`110` lattice waters placed inside `8.0 A` plus `818` untouched outer bulk waters; `111` waters inside `8.0 A` after CPU minimization, `1.5482 g/mL`, `1.571x` bulk) | Exceeds both `110` waters and `1.25x` bulk density without depleting the outer bath. OpenMM CPU energy minimization removes steric clashes before dynamics begins. |
| Shifted chemical potential failing twin | `mu_ex = -5.50 kcal/mol` (`+0.59 kcal/mol` shift), started from `887`-water bulk (`69` sphere waters at `t = 0`) | By Gibbs-Duhem compressibility (`Delta P ~ 1350 bar`), `-5.50 kcal/mol` compresses liquid TIP3P by `~7%` to `9%` (`~1.05` to `1.08 g/mL`), refuting `[0.9558, 1.0158] g/mL` only if real insertions occur. |
| `grand` 1.1.0 dispersion correction enforcement | Explicit `sampler.custom_nb_force.setUseLongRangeCorrection(True)` after `StandardGCMCSphereSampler` init | Code inspection of `grand/samplers.py` lines `183` to `184` found `nonbonded_force.setUseDispersionCorrection(False)` called before copying `getUseDispersionCorrection()` to `custom_sterics`. Explicit activation restores true `UseDispersionCorrection = True` for `grand_10a_dispon`; legacy `grand` scripts without this call ran with dispersion off. |
| Sampling budget and equilibration discard | Loch: `500` cycles x `2.0 ps` (`1.00 ns`, `500,000` attempts, `200` cycles discarded + Chodera `t0`); Grand: `400` cycles x `2.0 ps` (`0.80 ns`, `240,000` attempts, `160` cycles discarded + Chodera `t0`) | Provides `0.40 ns` (`Loch`) and `0.32 ns` (`Grand`) minimum relaxation for `~39` to `71` net water transfers before production averaging, keeping at least `150` (`Loch`) and `120` (`Grand`) stationary production cycles. |
| SLURM GPU packing | `K = 4` homogeneous single-core tasks per GPU across `18` array tasks (`--array=0-17`, `--cpus-per-task=4`, `--gres=gpu:1`) | Groups tasks by engine (`0..5` `loch_12a_switch`, `6..11` `grand_10a_dispon`, `12..17` `loch_7p5a_somd2`) so all `4` workers in each pack share one Python environment and similar runtime, avoiding idle CPU charges under `thira` fair-share scheduling. |

## Stage-1 CPU Execution and Claimcheck Adjudication (`2026-12-27`)

All five Stage-1 pre-registered claims pass on local CPU, and all `72` tasks are staged on `thira:/work/ben/bulk_tip3p_permeable_engine_ka`.

| Staged Input State | Active Waters Inside `8.0 A` (`waters`) | Total Box Waters (`waters`) | Initial Sphere Density (`g/mL`) | Minimum Periodic `O-O` Distance (`A`) | Unrestrained PME Energy per Water (`kcal/mol`) | Source File |
|---|---|---|---|---|---|---|
| `empty_eq` (`t = 0` after sphere deletion) | `0` | `818` active (`69` deleted to ghost pool) | `0.0000` | `2.4676` | n/a (`t = 0` ghost state) | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/bulk_tip3p_permeable_engine_ka/data/staged_tasks_72.csv` |
| `bulk_eq_base` (`failing_twin_m5p5` start) | `69` | `887` | `0.9625` | `2.4676` | `-11.09` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/bulk_tip3p_permeable_engine_ka/data/stage1_manifest_sha256.json` |
| `overfilled_110_base` (`overfilled_eq` start) | `111` | `928` | `1.5482` | `2.5991` | `-11.1167` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/bulk_tip3p_permeable_engine_ka/data/stage1_manifest_sha256.json` |

| Claim ID | Method | Estimate | 95% Interval and Resampling Unit | `p` Value | `R^2` | Verdict | Source File |
|---|---|---|---|---|---|---|---|
| `P52_STAGE_KA1_all_72_staged_tasks_and_initial_states_verified_KNOWN_ANSWER` | `binomial_count` | `1.0000` (`72/72`) | `[0.9501, 1.0000]` (`72` `task_uid`, Clopper-Pearson) | `4.24e-22` | `null` | `agrees` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/bulk_tip3p_permeable_engine_ka/results/claims.json` |
| `P52_STAGE_KA2_adams_b_and_density_algebra_exact_KNOWN_ANSWER` | `binomial_count` | `1.0000` (`8/8`) | `[0.6306, 1.0000]` (`8` `check_id`, Clopper-Pearson) | `0.00781` | `null` | `agrees` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/bulk_tip3p_permeable_engine_ka/results/claims.json` |
| `P52_STAGE_KA3_all_8_clean_receipt_fixtures_accepted_KNOWN_ANSWER` | `binomial_count` | `1.0000` (`8/8`) | `[0.6306, 1.0000]` (`8` `fixture_id`, Clopper-Pearson) | `0.00781` | `null` | `agrees` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/bulk_tip3p_permeable_engine_ka/results/claims.json` |
| `P52_STAGE_FT1_zero_of_8_corrupt_receipt_fixtures_accepted_CONTROL` | `binomial_count` | `0.0000` (`0/8`) | `[0.0000, 0.3694]` (`8` `fixture_id`, Clopper-Pearson) | `0.00781` | `null` | `agrees` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/bulk_tip3p_permeable_engine_ka/results/claims.json` |
| `P52_STAGE_RC1_canonical_null_sign_flip_24_per_engine_CONTROL` | `sign_flip_mean` | `-0.000772 g/mL` | `[-0.001723, 0.000163] g/mL` (`72` `task_uid`, `9,999` sign-flip draws) | `0.116` | `null` | `agrees` | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/bulk_tip3p_permeable_engine_ka/results/claims.json` |
