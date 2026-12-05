# Commentary: Minimum Adjacent MBAR Overlap Across 9 Stage-1 OpenFE Slice Tasks

Hsp90 alpha (`hsp90_kung`, PDB `3RLP`), 9 Stage-1 OpenFE `RelativeHybridTopologyProtocol` tasks across 3 perturbation edges and 3 hydration modes (`/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_openfe/data/slice_runs.csv`); one bar is one 11-window HREX RBFE task (minimum first off-diagonal MBAR state overlap across bound and free legs); no error bars are drawn because each bar shows the single-replicate overlap minimum of one Stage-1 validation task.

- **X-axis groups (n = 3 edges)**: `cmpd 9 -> cmpd 7` (`labile`, ring breaking), `cmpd 12 -> cmpd 10` (`dewet_structural`), and `cmpd 16 -> cmpd 17` (`intact_structural`).
- **Bar colours**: grey (`unseeded_dry`), blue (`crystal_retained`), red (`gcmc_seeded`).
- **Dashed horizontal line**: pre-registered overlap floor (`0.03`).
