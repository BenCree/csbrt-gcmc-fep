# Plan

## Where it stands (2026-09-26)

A scalar water term has not helped. Desolvation (PM6/COSMO) made ranking worse
on 490 A71EV2A complexes (exp7: -0.199 [-0.356, -0.077]); the GCMC network in
miel's score changed nothing (rho -0.251 against -0.253 dry); and neither beats
heavy-atom count, with every partial given heavy atoms spanning zero. Averaging
the network into one number throws away its structure. The next step keeps it.

## Queued: water-network dynamics as a graph (Ben, 2026-09-25)

Registered only once dense trajectories that keep the waters at every frame
exist. Candidates: the z-ml TYK2 dense set (all atoms every 1 ps), P2w alanine
dipeptide (box frames every 10 ps), SAMPL host-guest runs (fe_ladder rung 3b),
the chignolin reference. The GCMC runs here saved maps, not dense frames.

Per frame, a graph:
- nodes: water oxygens within 8 to 10 A of the ligand, ligand heavy atoms,
  polar pocket atoms; node features: MACE per-atom invariant descriptors;
- edges: hydrogen bonds by geometry (O-O <= 3.5 A, angle <= 30 degrees), water
  to water all to all in the shell, ligand to water, ligand to protein;
- graph-level features: every ligand dihedral, and which dihedral states
  coincide with a ligand-water bond.

Shape in 3-D per frame: degree distribution, clustering, rings of 3 to 6
waters, shortest bridging paths from ligand polar atoms to bulk, persistent
homology of the water-oxygen point cloud, Laplacian spectrum, gyration tensor.

Dynamics across frames: hydrogen-bond lifetimes and water residence times,
ring and bridge formation events, and a time-lagged embedding (SPIB or tICA on
the graph features) to find slow water rearrangements, which are also candidate
features for FEP windows with hidden water barriers.

Controls: a degree-preserving random graph at the same density; time-shuffled
frames for the dynamic features; a bulk-water shell away from the ligand. The
standard is heavy-atom count, with the partial given it reported; A71EV2A's 175
clusters resolve correlations of about 0.3.

## Housekeeping

- Make each project self-contained: replace absolute paths into al_mace with
  paths inside this repository or declared inputs on /work.
- Tabulate the occupancy ladder so G1 and G2 in `miel_water_ab` can be
  adjudicated.
- Build or retire `gcmc_water_rescore`.
