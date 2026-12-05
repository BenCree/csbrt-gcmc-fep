# Commentary: Static 3RLP Crystal Waters vs Stage-1 Loch GCMC Pocket Waters Around cmpd_9

System: human Hsp90 alpha (`3RLP`), comparing the `3` static restored crystal waters (`W901`, `W902`, `W903`) against the `n = 44` Loch GCMC equilibrated pocket waters within `8.0` A of `cmpd_9` from Stage-1 `gcmc_seeded` (`complex_receptor.pdb` aligned onto `3RLP` with backbone C-alpha RMSD `0.87` A). No error bars are drawn because each sphere marks a single coordinate frame.

- **Finding**: Static crystal waters clash with `cmpd_9` at `1.79` A, whereas Loch `gcmc_seeded` water sampling vacates the clashing pyrrole subsite (`2.42` A minimum heavy-atom clearance) while preserving hydration near `Asp93`.
- **Bright-orange sticks**: bicyclic `cmpd_9` (`20` heavy atoms).
- **Red spheres (`sphere_scale = 0.35`)**: static `3RLP` buried crystal waters (`W901`, `W902`, `W903`).
- **Hotpink thick dashed lines (`dash_radius = 0.12`)**: crystal-water steric overlaps `< 2.0` A with `cmpd_9`.
- **Marine spheres (`sphere_scale = 0.30`)**: Stage-1 Loch `gcmc_seeded` pocket water oxygens within `8.0` A of `cmpd_9`.
