# Commentary: Steric Collision Between cmpd_12 and Restored 3RLP Crystal Waters

System: human Hsp90 alpha (`3RLP`), single input complex of bicyclic pyrrolopyrimidine `cmpd_12` with the `3` restored buried crystal waters (`W901`, `W902`, `W903`) and polar pocket anchor residues (`Asp93`, `Asn51`, `Ser52`, `Thr184`, `Phe138`). No error bars are drawn because coordinates come directly from the crystallographic input pose (`ligands.sdf`) and `hsp90_kung_3rlp_crystal.pdb`.

- **Finding**: Heavy atoms of `cmpd_12` sit within `0.20` A of restored crystal water `W902` (`< 2.0` A cutoff), producing a severe steric collision that static `crystal_retained` setups must relax or displace.
- **Bright-orange sticks with heteroatom colors**: `cmpd_12` (`21` heavy atoms).
- **Red spheres (`sphere_scale = 0.35`)**: restored buried `3RLP` crystal waters (`W901`, `W902`, `W903`).
- **Thick magenta dashed lines (`dash_radius = 0.12`)**: heavy-atom steric collisions `< 2.0` A (minimum distance `0.20` A).
- **Grey85 transparent cartoon and light-grey sticks**: `3RLP` backbone and pocket residues (`Asp93`, `Asn51`, `Ser52`, `Thr184`, `Phe138`).
