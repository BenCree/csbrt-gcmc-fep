# EV-A71 2A protease site-rank reproducibility per ligand

- **System:** EV-A71 2A protease pyrrolidine chemical series (32 ligands, 6 independent GCMC replicas each, 33 common hydration sites).
- **Cohort size:** 32 ligands (11 with leave-one-replica-out accuracy above 1/32 chance, 21 at or below 1/32).
- **What one point is:** One ligand, plotting its median Spearman rank correlation across the 15 within-ligand replica pairs on the horizontal axis against the Spearman rank correlation between its two three-replica half-averages (replicas 1 to 3 against replicas 4 to 6) on the vertical axis.
- **Marks and colours:** Blue circles mark ligands whose six-replica leave-one-replica-out nearest-centroid accuracy exceeds the 1/32 uniform random baseline; vermilion squares mark ligands at or below 1/32; the grey dashed line is the identity line y = x.
- **Error bars:** None; each coordinate summarizes the deterministic six-replica distribution for one ligand.
