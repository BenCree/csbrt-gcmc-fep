# Holo Grand-Canonical Water Placement F1 Against Matched Plain Molecular Dynamics and Baselines

**Paired per-receptor panels compare holo grand-canonical water placement F1 against plain molecular dynamics, polar contacts, and random points.**

- System: Water-stripped `PLA15` holo crystal complexes (`R = 8.0 A`; crystal waters at resolution `<= 2.5 A`, occupancy `>= 0.50`, `B < 40.0 A^2`).
- Cohort size: `12` scored receptors (`3` paired seeds per receptor; `0`-water receptors sit in `data/f1_excluded.csv`).
- One point: One independent `PLA15` receptor (`3`-seed mean one-to-one Hungarian `F1` within `1.4 A` at site occupancy `>= 0.50`).
- Left panel marks and lines: Filled teal circles (`#1E847F`) plot holo grand-canonical `F1` against matched `0.50 ns` plain NPT molecular dynamics `F1`. Filled indigo squares (`#446D9C`) plot holo grand-canonical `F1` against the greedy polar-contact standard (`2.5` to `3.3 A` protein `N`/`O` contacts). Filled terracotta triangles (`#C95D3F`) plot holo grand-canonical `F1` against `200` uniform accessible-volume draws (`>= 2.6 A` protein and ligand clearance). The dashed slate line (`#8A969C`, `0.65 pt`) marks `y = x` parity.
- Right panel marks and lines: Filled teal circles (`#1E847F`), indigo squares (`#446D9C`), and terracotta triangles (`#C95D3F`) show paired per-receptor differences (`F1_GCMC - F1_comparator`) ordered by `F1_GCMC - F1_MD`. The vertical dashed slate line (`#8A969C`, `0.65 pt`) marks zero difference.
- Error bars: Left-panel horizontal and vertical bars show standard deviation across `3` seeds per receptor; right-panel horizontal bars show standard deviation of paired seed differences (`F1_GCMC - F1_MD`) across the `3` shared-start seeds.
