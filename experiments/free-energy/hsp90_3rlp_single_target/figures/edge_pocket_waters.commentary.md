# Commentary: Edge Error by Pocket Water Regime for hsp90_kung (3RLP)

Data directory: `/home/ben/code/projects/free-energy/experiments/hsp90_3rlp_single_target/data`.

Points show the 13 OpenFE perturbation edges of `hsp90_kung` (`3RLP`), comparing published OpenFE 2024 (no bound-leg GCMC, stripped pocket crystal waters) absolute ddG error against Schrodinger FEP+ 21-4 (active GCMC) absolute ddG error (`data/edges.csv`).

- **Red circles (`labile`, n = 3)**: edges displacing 1 to 2 buried `3RLP` crystal waters, including the two ring-breaking edges (`cmpd 9 -> cmpd 7`, `cmpd 9 -> cmpd 8`).
- **Orange squares (`dewet_structural`, n = 6)**: edges where conserved buried `3RLP` waters were stripped in the benchmark input `protein.pdb`.
- **Blue triangles (`intact_structural`, n = 4)**: edges where conserved buried pocket waters remained present.
- **Black outer rings (n = 3)**: the three Stage-1 slice archetype edges (`cmpd 9 -> cmpd 7`, `cmpd 12 -> cmpd 10`, `cmpd 16 -> cmpd 17`).
