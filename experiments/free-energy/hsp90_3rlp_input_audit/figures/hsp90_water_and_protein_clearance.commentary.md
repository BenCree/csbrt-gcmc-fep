# Commentary: Protein and Crystal-Water Heavy-Atom Clearance Across 11 hsp90_kung Ligands

Hsp90 alpha (`hsp90_kung`, PDB `3RLP`), `11` congeneric ligands in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_input_audit/data/ligands_audit.csv`; one point is one input ligand pose from `ligands.sdf` measured against receptor heavy atoms and the `3` restored buried `3RLP` crystal waters (`W901`, `W902`, `W903`); no error bars are drawn because each value is a deterministic Euclidean minimum distance on the single crystallographic input pose.

- **Red circles (`n = 9`)**: ligands within `2.0` A of at least one restored buried crystal water (cmpd 16, cmpd 9, cmpd 13, cmpd 14, cmpd 15, cmpd 17, cmpd 11, cmpd 12, cmpd 10).
- **Blue squares (`n = 2`)**: ligands at `>= 2.0` A from all three restored buried crystal waters (cmpd 7, cmpd 8).
- **Vertical dashed line**: `1.5` A protein heavy-atom steric clash threshold (all `11` ligands exceed this threshold).
- **Horizontal dotted line**: `2.0` A crystal-water steric displacement threshold.
