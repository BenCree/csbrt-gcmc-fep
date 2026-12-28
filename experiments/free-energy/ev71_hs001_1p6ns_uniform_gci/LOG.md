# Experiment Log: EV-A71 2A HS001 1.60 ns/Window 44-Window Uniform Loch GCI Hysteresis Test

## 2026-12-27 Pre-Registration Lab-Book Entry (`ACT32` / `PLAN-D1-HS001`)

1. Question: Does scaling uniform 3D sphere and SO(3) GCMC sampling fourfold to `1.60 ns/window` (`320` cycles) across `44` overlap-dense windows close `EV-A71 2A HS001` wet-minus-dry hysteresis within `[-1.50, 1.50] kcal/mol`?
2. Files, rows, and independent units: Sixteen `44`-window coupled CUDA replica-exchange runs on `/work/ben/ev71_hs001_1p6ns_uniform_gci/inputs/ev71_2a_x7259a_uvt2.{prmtop,rst7}` write `16` task receipts (`task_uid`) and `8` paired-seed rows (`seed_id`) compared against `0.40 ns/window` uniform (`paired_ev71_2a_hs001.csv`) and `1.20 ns/window` screened-voxel (`r2_paired_ev71_spo_vs_uniform_8.csv`) tables.
3. Method and choices: Insert `8` transition-zone midpoints (`[-15.4, -14.4, -13.1, -11.6, -10.0, -8.35, -6.625, -4.875]`) into the `36`-window schedule (`[-30.0, -4.0]`), run `320` cycles (`400` uniform attempts, `2,500` MD steps, `88` swaps/cycle, symmetric `N = 0` Hastings mask), log `E/P/T/V/Density`, and score `GC-TI`, `BAR`, and `1D GC-MBAR` without editing `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt/`.
4. Controls: Known-answer claims verify input SHA-256 digests, single `50%` `N = 0` Hastings virtual-deletion symmetry, `44`-window schedule invariants, synthetic Langmuir `BAR`/`MBAR` parity, `8` clean versus `8` corrupt receipts, thermodynamic stationarity, and Guard-8 GPU-hours; the standard baseline is `0.40 ns/window` uniform Loch; random controls run exact `2^8` and `2^16` `sign_flip_mean` tests.
5. Units: Free energies carry `kcal/mol`, temperature carries `K`, box volume carries `nm^3`, density carries `g/cm^3`, pressure carries `bar`, acceptance and overlap carry `%` and `1`, clearance carries `A`, duration carries `ns`, checks carry `boolean`, and packed GPU cost carries `h`.
6. Cost: Sixteen coupled `44`-window tasks (`1,126.40 ns` aggregate MD) pack `K = 4` single-core workers per GPU across `4` SLURM array packs (`--array=0-3`, `--mem=14G`, `--time=36:00:00`, `--nice=100`, `--exclude=g0,g1`) on `thira` for `~22.5 h` wall clock per pack (`~90.00 GPU-h` total).

## Authorized Rule 6 Defaults and Implications (`ACT32` / `PLAN-D1-HS001`)

| Choice | Chosen Value | Physical Implication |
|---|---|---|
| Per-window duration | `1.60 ns/window` (`320` cycles x `2,500` MD steps x `2.0 fs`, `50%` equilibration discard) | Isolates a fourfold sampling increase over the `0.40 ns/window` (`80`-cycle) uniform baseline and exceeds the `1.20 ns/window` (`240`-cycle) `SPO-GCI` benchmark by `33%`. |
| Adams `B` schedule | `44` overlap-dense windows (`DENSE_B_44`, `[-30.0, -4.0]`, `max dB <= 0.875` over `[-24.25, -4.0]`) | Eliminates schedule spacing as a confound against `ev71_spo_hysteresis_240cyc_44win_closure` while retaining all `36` baseline windows as an exact subset. |
| Empty-sphere detailed balance | Single `N = 0` virtual-deletion Hastings mask (`fix_n0_hastings = True`) with saved `(host_rng, hastings_rng)` states | Restores exact `50%` insertion proposal weight at `N = 0` across multiplexed persistent CUDA slots without modifying `loch` or `csbrt/src/csbrt/`. |
| Pocket and boundary | `EV-A71 2A HS001` (`(13.7307, 35.1863, 42.4111) A`, `R = 4.00 A`, `permeable`, `100` ghosts, `k_CA = 100.0 kJ/(mol*nm^2)`) | Matches `paired_bidirectional_hysteresis_d3d4` and `ev71_spo_hysteresis_240cyc_44win_closure` identically. |
| Closure criterion | `[-1.50, 1.50] kcal/mol` on paired `N = 8` wet-minus-dry continuous `GC-TI`, cross-checked against `BAR` and `1D GC-MBAR` | Matches the pre-registered `SPO-GCI` closure band (`N >= 6` required for `alpha = 0.05`; `N = 8` has exact two-sided `sign_flip_mean` floor `p = 2/256 = 0.0078125`). |
| GPU packing and memory | `K = 4` single-core workers per GPU (`--array=0-3`, `--cpus-per-task=4`, `--gres=gpu:1`, `--mem=14G`, `--max-active-contexts 2`, `--pressure-stride 2`) | Direct OpenMM integrator stepping avoids Sire swap-file growth and keeps four multiplexed `44`-walker workers within `14 GB` host RAM and `< 10 GB` VRAM. |
