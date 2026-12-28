# EV-A71 2A HS001 1.60 ns/Window 44-Window Uniform Loch GCI Hysteresis Test (`ACT32` / `PLAN-D1-HS001`)

Scaling uniform 3D sphere and SO(3) GCMC sampling fourfold to `1.60 ns/window` tests whether simulation length alone closes buried two-water hysteresis on `EV-A71 2A HS001`.

## Experimental Design and Recorded Rule 6 Choices

| Parameter | Setting | Reference Path or Rationale |
|---|---|---|
| Target system | `EV-A71 2A` complex with ligand `x7259a` (`HS001`) | `/home/ben/gci_perm_vs_rest_inputs/ev71_2a_x7259a_uvt2.{prmtop,rst7}` |
| Sphere geometry | `(13.7307, 35.1863, 42.4111) A`, `R = 4.00 A`, `permeable`, `100` ghosts, `k_CA = 100.0 kJ/(mol*nm^2)` | Matches `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/paired_bidirectional_hysteresis_d3d4` |
| Adams `B` schedule | `44` overlap-dense windows (`DENSE_B_44` spanning `[-30.0, -4.0]`, `max dB <= 0.875` over `[-24.25, -4.0]`) | Matches `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/ev71_spo_hysteresis_240cyc_44win_closure` |
| Sampling per window | `320` cycles x `2,500` MD steps x `2.0 fs` = `1.60 ns/window` (`400` uniform attempts/cycle, `88` swaps/cycle) | Fourfold longer than `0.40 ns/window` uniform baseline; `33%` longer than `1.20 ns/window` `SPO-GCI` |
| Cohort and seeds | `16` coupled `44`-window tasks (`8` paired seeds `seed_00..seed_07`, wet-start and dry-start) | All `16` RNG seeds verified disjoint from `d3d4`, `perm_vs_rest`, `e6`, and `r2` manifests |
| Thermodynamics and estimators | Per-cycle `E/P/T/V/Density` (`--pressure-stride 2`); `GC-TI`, `Ross-2017`, `BAR`, and `1D GC-MBAR` | Evaluates last `50%` (`160` cycles = `0.80 ns/window`) after `0.80 ns/window` equilibration |
| SLURM packing | `4` array packs (`--array=0-3`, `K = 4` tasks/GPU, `--cpus-per-task=4`, `--gres=gpu:1`, `--mem=14G`, `--time=36:00:00`, `--nice=100`, `--exclude=g0,g1`) | Targets `/work/ben/ev71_hs001_1p6ns_uniform_gci` on `thira` (`~90.00 GPU-h` estimated budget) |
