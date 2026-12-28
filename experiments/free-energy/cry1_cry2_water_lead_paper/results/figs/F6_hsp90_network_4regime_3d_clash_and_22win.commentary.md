# Figure 6 Commentary: Hsp90 3RLP Transformation Network, Four-Regime Water Displacement, 22-Window OpenFE TI/MBAR Parity, and W903 Clash Forensics

- **Panel a**: Complete `11`-ligand (`C7` to `C17` 2D structures) `13`-edge `Hsp90 3RLP` transformation graph colored by physical water regime.
- **Panel b**: Stationary `GCMC` occupancies (`W902`, `W901`, `W903`, `HOH A6`) segmented into Regimes I to IV.
- **Panel c**: Initial (`0 ns`) versus final (`6.0 ns`) buried triad water counts (`Spearman rho = 0.889`), confirming kinetic water trapping during HREX.
- **Panel d**: `ACT22b` `13`-task `22`-window `OpenFE` completion (`13/13` tasks pass `0.03` overlap floor, mean `0.075`) showing soft-core `TI` versus `MBAR` parity (`r = 1.00, R^2 = 0.999`) and the `N = 6` exact sign-flip `C13 -> C17` trapped-`W903` bias (`+6.76 kcal/mol, p = 0.0312`).
- **Panels e to h**: Locked-camera 3D `PyMOL` pocket progression across Regimes I to III and the `1.33 Å` `W903`-to-`C17` nitrile clash.
- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/benchmark_water_bfactor_nnp_and_hsp90_corr/data/hsp90_all13_corr.csv`, `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_occupancy_and_gci_atlas/data/s0_hsp90_ligands.csv`, `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_end_water_check/data/stage2_end_waters_tasks.csv`, `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe_22win_spo_ti_completion/data/openfe_22win_tasks.csv`.
