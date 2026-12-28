# Open-Source Grand-Canonical Pocket Hydration and Prospective Lead Discovery for Mammalian CRY1 and CRY2

## Abstract

Buried binding-site water networks govern ligand affinity, cooperativity, and selectivity, yet occluded pockets trap solvent across nanosecond simulations. Here we build an open-source grand-canonical hydration and polarizable neural-network workflow, validate it across published benchmarks, and screen mammalian circadian cryptochromes CRY1 and CRY2. Coupled chemical-potential exchange restores monotonic hydration isotherms while active reflective sphere walls stop open-groove bulk solvent inflow without perturbing enclosed cavities. Dynamically screened 6D Spatial-Polar Orientational Monte Carlo accelerates crowded water insertion while preserving detailed balance and closing bidirectional EV-A71 hysteresis. Across holo PLA15, Hsp90 3RLP, EV-A71 2A, and diverse protein crystals, grand-canonical placement recovers native pocket waters above random controls. Polarizable MACE-POLAR-1M and UMA potentials agree on explicit hydrated pocket energetics and track cryogenic thermal order on persistent EV-A71 sites. Pre-perturbation water seeding lowers ligand free-energy errors across most published Water-Set targets and rescues structural dewetting transitions in Hsp90. Replicate forensics on EV-A71 refute retrospective network filters while distinct grand-canonical starting frames recover every failing perturbation. Across strictly deposited CRY1 and CRY2 PDB crystals, active-wall titrations and polarizable decompositions separate conserved histidine-bridging anchors from labile entrance waters. Meanwhile, CRY1 Trp399 rotates across side-chain basins on a fixed alpha helix. Co-crystallized modulators preserve conserved anchors while displacing labile entrance waters. Ranking docked Nagoya ITbM compounds across orthogonal cutout energetics, ProLIF contact mimicry, and labile displacement nominates fully listed single-isoform and dual-isoform scaffolds. Polarizable quantum cutouts expose rigid cross-crystal clashes and guide explicit-solvent dynamic testing.

## Introduction

Binding inside an enclosed protein pocket is a thermodynamic exchange between ligand functional groups and ordered solvent molecules¹⁻³. Deeply buried structural waters form bridging hydrogen bonds that link ligands to polar pocket side chains⁴,⁵. Displacing tightly bound network waters without compensating polar interactions incurs steep free-energy penalties⁶,⁷. Conversely, expelling frustrated solvent molecules from sterically crowded cavities releases favorable translational and orientational entropy. Narrow protein channels, however, stall spontaneous water exchange well past nanosecond molecular dynamics timescales⁸,⁹. Fixed-water alchemical simulations consequently trap starting solvent states in dry or overcrowded geometries throughout perturbation windows¹⁰,¹¹. Whether a growing substituent expels a trapped water or leaves a vacuum void therefore depends on arbitrary starting coordinates.

Approximate structure-based scoring functions avoid explicit solvent sampling altogether or rely on rigid grid approximations (Table 1). Dry docking engines score receptor shape complementarity rapidly but omit cooperative water expulsion costs and bridging polarization¹²,¹³. Inhomogeneous solvation and integral-equation grid methods estimate rigid hydration thermodynamics on empty apo pockets, yet miss solute-induced polarization and ligand-water reorganization⁵,⁷. Proprietary free-energy packages pair grand-canonical equilibration with commercial force fields, whereas blind community challenges still expose failures on occluded solvent networks¹⁴⁻¹⁷. Standard uniform grand-canonical Monte Carlo addresses equilibrium hydration formally, yet suffers severe steric rejection in holo pockets and unconfined open-groove bulk leaks¹⁸⁻²¹. Resolving both sampling bottlenecks within an open-source framework is essential for transparent free-energy prediction and prospective structure-based discovery.

Here we integrate open-source grand-canonical water sampling, active reflective titration boundaries, polarizable neural-network scoring, and interaction-fingerprint analysis into one reproducible workflow²⁰⁻²². Prospective claims, known-answer tests, and random controls are registered before evaluation through Claimcheck, while post-data diagnostics are explicitly disclosed²³. We establish physical accuracy across three sequential acts moving from sampling mechanics to published benchmarks and prospective circadian lead discovery (Fig. 1). In Act one, we pair coupled chemical-potential replica exchange and reflective active walls with dynamically screened 6D Spatial-Polar Orientational insertion²⁴,²⁵. In Act two, we validate crystallographic water recovery, explicitly polarizable MACE-POLAR-1M and many-body equivariant Universal Models for Atoms (UMA) energetics, and relative binding free energies²⁶⁻³⁰.

In Act three, we apply the calibrated toolkit strictly across 18 deposited RCSB Protein Data Bank structures of mammalian paralogs CRY1 and CRY2³¹⁻³⁷. Selective small-molecule stabilization of CRY1 and CRY2 tunes mammalian circadian period through subtle entrance-lid rotamers and conserved cofactor-cleft hydration. Despite high primary-pocket sequence conservation, isozyme-selective ligands discriminate between CRY1 and CRY2 by coupling side-chain remodeling to water displacement. We compare predicted cryptochrome hydration networks directly against co-crystallized modulators across both paralogs without cross-isoform pooling. Finally, we rank 34,447 docked Nagoya University ITbM chemical-library compounds across protein-ligand interaction fingerprints (ProLIF) and hydration observables³⁸,³⁹. Nominated leads are then tested directly in explicit-solvent dynamics.

## Results

### Coupled chemical-potential exchange and active titration boundaries

Our open-source grand-canonical integration (GCI) workflow first verifies deterministic preparation, coupled isotherm monotonicity, dual-estimator parity, and boundary confinement on general benchmarks (Fig. 1; Fig. 2; Table 1; Table S1). Automated staging passes validation across all 8 of 8 targets in the published 8-target relative free-energy benchmark (Water-Set) with collision-free seed derivation (Table S1)²⁰,²¹. When grand-canonical titrations run as isolated single-walker chemical-potential sweeps, metastable pocket occupancies persist across adjacent dimensionless chemical-potential (Adams) states. In archived single-walker sweeps, every independent trajectory suffers non-monotonic step inversions (9 of 9), shifting isotonic versus raw integration by 0.55 kcal/mol (Fig. 2). Coupling chemical-potential windows through Hamiltonian replica exchange eliminates those metastable traps and restores monotonic adjacent pairs across all 35 of 35 intervals (Fig. 2; Table S1)²⁴.

Dual statistical-mechanical estimators next verify exact free-energy integration before protein hydration profiles are interpreted (Table S1). Comparing independent differential and multistate estimators guards against quadrature discretization bias across steep cooperative hydration steps. Both grand-canonical thermodynamic integration (GC-TI) and 1D multistate Bennett acceptance ratio (MBAR) recover analytical partition-function curves to machine tolerance (8 of 8; Table S1)²⁴,⁴⁰,⁴¹. Across hydrated Hsp90 3RLP network titrations, thermodynamic integration and 1D MBAR agree within 0.05 kcal/mol, while slower window equilibration suppresses nonequilibrium ramp hysteresis (Table S1).

Systematic testing across permeable versus reflective active-wall spheres (96 of 96 verified tasks) reveals why surface grooves require explicit boundary confinement (Fig. 2; Table 3; Table S1). Inside open-groove bromodomain TAF1(2) 5I1Q, where solvent faces an exposed cleft, permeable spheres admit bulk water prematurely at low chemical potentials (Fig. 2). That unphysical peripheral inflow creates a -31.32 kcal/mol hydration free-energy divergence relative to active reflective wall confinement at 4.29 Å (Fig. 2). Conversely, naturally enclosed cavities in Hsp90 3RLP C9 (permeable-minus-wall shift -0.09 kcal/mol) and Thrombin 2ZFF (shift -2.29 kcal/mol) prevent low-potential solvent entry on their own. Across 3 nonbonded engine configurations scored separately, permeable bulk TIP3P spheres reproduce standard liquid density (0.99 g/mL, 0.98 g/mL, and 0.98 g/mL; Table 3; Table S1). Inside fixed-volume periodic boxes, however, extra initial active waters compress surrounding bulk solvent and leave small positive overfilled-minus-empty density offsets (Table S1). Raising chemical potential at constant volume likewise increases sphere density consistently while bulk compression caps absolute shifts (Table S1). Placing a reflective active wall inside pure bulk measures the expected geometric caging cost (Table S1)⁴². Together, coupled chemical-potential exchange and reflective active walls establish a thermodynamically consistent foundation for open and enclosed binding pockets alike.

### Dynamically screened 6D SPO-GCMC insertion and EV-A71 hysteresis closure

Even with coupled replica exchange and sealed boundaries, uniform grand-canonical water insertions suffer severe steric and electrostatic rejection inside crowded pockets (Fig. 3). Dynamically screened 6D Spatial-Polar Orientational (SPO) Monte Carlo resolves this bottleneck while preserving exact microscopic reversibility (Fig. 3; Fig. S1; Table S1)²⁵,⁴³,⁴⁴. First, a clipped cubic cavity grid at 1.25 Å spacing screens out steric overlaps against receptor, ligand, and active water coordinates (Fig. 3). Second, candidate water dipoles sample tempered Boltzmann cones around chiral octahedral rotations mixed with an adaptive uniform Haar floor (Fig. 3). Third, two-stage Metropolis-Hastings acceptance divides insertion weights and multiplies deletion weights by the exact 6D proposal enhancement factor (Fig. 3).

Analytical balance tests and continuum benchmarks confirm zero thermodynamic bias across discrete and continuous proposal implementations (Fig. 3; Fig. S1; Table S1). Preserving exact proposal normalization ensures that accelerated insertion kinetics never distort stationary grand-canonical free energies. All 12 of 12 screened-voxel balance invariants and all literature orientational-bias transcriptions pass to machine precision (Table S1). Continuum two-stage SPO proposal densities match discrete Rosenbluth orientational sampling within -0.0028 across pocket test states (Fig. S1)⁴⁵⁻⁴⁷. Across those continuum states, screened 52 deg SPO raises insertion acceptance rate over uniform proposals by an additive 1.15 % (Fig. 3). It also outperforms 3D cavity-only biasing while preserving unbiased pocket occupancy (Table S1).

We next tested bidirectional convergence on buried two-water site HS001 of enterovirus A71 (EV-A71) 2A protease bound to x7259a (Fig. 3; Table 3; Table S1). Under short uniform sweeps, wet-start and dry-start titrations fail to meet, leaving -5.75 kcal/mol wet-minus-dry hysteresis (Fig. 3). Even extending uniform sampling across 44 windows and 320 cycles (70.4 ns total) fails to close hysteresis (-3.36 kcal/mol; Fig. 3; Table 3). At the identical short simulation budget, dipole-steered 52 deg SPO shifts absolute hysteresis by -4.28 kcal/mol to -1.47 kcal/mol (Fig. 3). Expanding the coupled SPO schedule to 44 windows and 240 cycles (52.8 ns) closes wet-minus-dry hysteresis to -0.78 kcal/mol inside the 1.5 kcal/mol target band (Fig. 3). Despite shorter simulation time, expanded SPO lowers absolute hysteresis past extended uniform sampling (2.58 kcal/mol) through 10.61-fold higher exchange acceptance (Table 3; Table S1). That expanded SPO schedule shifts absolute hysteresis from short uniform sweeps by -4.97 kcal/mol with a 6.23 speedup and exact MBAR concordance (Table S1). Directional proposal steering and coupled chemical-potential exchange thus converge buried pocket hydration from opposite wet and dry starting states.

### Holo crystallographic water recovery and polarizable neural-network energetics

With sampling mechanics established, Act two benchmarks crystallographic water recovery and polarizable neural-network energetics across independent non-cryptochrome protein cohorts (Fig. 4; Fig. S2; Fig. S3; Table 2). Across paired holo runs on the 15-complex active-site benchmark (PLA15, 12 qualifying hydrated crystals)⁴⁸, holo SPO-GCMC beats accessible-volume random placement on site-recovery F1 across 10 of 12 receptors (Fig. 4; Table 2). Paired SPO-GCMC and pre-solvated molecular dynamics achieve comparable site-recovery F1 when solvent channels remain open (paired F1 difference 0.03; Table 2; Table S2). On medicinal-chemistry series, free-ligand GCMC exceeds matched random controls by 0.10 on Hsp90 3RLP (mean F1 0.17) and 0.47 across 32 EV-A71 2A crystals (mean F1 0.52; Fig. 4; Table 2). Ray-traced 3D overlays of Hsp90 C7 and EV-A71 x6832a show high-occupancy GCMC clusters aligned directly onto crystallographic waters (Fig. 4). Across 14 cross-check crystals (Fig. S2), free-ligand placement beats uniform nulls (11 of 14) and pocket burial depth drives recovery (Spearman rho = 0.38; Table 2). Deeply enclosed polar sites restrict translational water drift, sharpening grand-canonical density peaks relative to solvent-exposed surface grooves.

Cross-potential benchmarks establish tight agreement between polarizable neural-network models on explicit hydrated cutouts while exposing continuum and cryogenic B-factor boundaries (Fig. 4; Fig. S2; Fig. S3; Table 2). On hydrated Hsp90 3RLP complexes evaluated without implicit solvent, MACE-POLAR-1M matches UMA across wet interaction energies (Spearman rho = 0.98) and three-body triad couplings (Spearman rho = 0.94; Fig. S3)²⁶,²⁷. Across PLA15 protein-ligand active-site complexes (Fig. S2)⁴⁸, MACE-OFF23 medium tracks quantum-mechanical references (Spearman rho = 0.84), survives pocket truncation, and matches OrbMol-v2 (Spearman rho = 0.95; Table 2)⁴⁹. On persistent single-water EV-A71 sites HS004 and HS009, UMA interaction energies track cryogenic thermal order (Spearman rho = -0.55; Fig. 4), whereas heterogeneous multi-crystal B-factors remain inconclusive globally (Table 2; Table S2)⁵⁰,⁵¹. Similarly, fixed-charge generalized Born continuum solvent MM/OBC2 (Spearman rho = 0.76) outperforms single-frame polarizable OBC2 rescoring on static Hsp90 poses (Fig. S3; Table 2)⁵²,⁵³. Standard continuum Born radii were parameterized specifically for fixed partial charges rather than polarizable multipoles. Explicit hydrated pocket representations therefore avoid implicit-solvent transferability mismatches while capturing cooperative multipole induction directly.

### Multi-target free-energy rescue and EV-A71 2A replicate-scatter forensics

We next tested where pre-perturbation water placement improves relative binding free energies and why fixed-water alchemical replicates diverge (Fig. 5; Fig. S4; Table 3; Table S2). Across 8 published Water-Set targets scored individually in Open Free Energy (OpenFE), water-aware protocols lower cycle-closed ligand root-mean-square error (RMSE) on 7 of 8 targets (p = 0.0703; Table 3)¹⁰,¹¹. Edge mean absolute error (MAE) likewise improves across most series (Fig. 5), led by buried-triad Hsp90 Kung (3.31 kcal/mol dry to 1.14 kcal/mol water-aware). Per-edge CHK1 versus BRD4 forensics (Fig. S4) isolate the governing structural mechanism. Water seeding rescues stripped labile bridge edges in CHK1 (3.75 kcal/mol to 0.82 kcal/mol; forensic gap 0.36 kcal/mol), whereas seeding adds variance across intact BRD4 ZA channels (Table 3; Table S2).

Replicate forensics across OpenBind EV-A71 2A protease perturbations (top 10 ligands depicted in Fig. 5) expose kinetic solvent divergence during fixed-water sampling²⁹,³⁰. Although initial replicates started from identical GCMC-equilibrated coordinates, independent velocity seeds split replicate one (Spearman rho = 0.70) from collapsed replicate two (Spearman rho = -0.06; Fig. S4). Across the perturbation graph, median three-replicate edge spread remains modest (0.33 kcal/mol), yet 5 of 51 outlier edges diverge sharply (Fig. 5; Table S2). Those replicate jumps track poor adjacent lambda phase-space overlap (Spearman rho = -0.39; Fig. 5) rather than unbound free-leg minimization defects (Table S2). Insufficient configurational overlap between neighboring alchemical states destabilizes multistate reweighting whenever trapped pocket waters reorganize inconsistently across independent trajectories.

Null-distribution testing refutes post-data graph pruning while pre-perturbation GCMC frame diversity resolves the underlying physical trap (Fig. 5; Table 3; Table S2). Connected random edge removals match or beat retrospective outlier pruning on 0.21 of draws (registered after the data existed; Fig. 5). Permuted edge weights likewise match or beat exploratory inverse-spread weighting on 0.56 of draws (registered after the data existed; Fig. 5). Instead, seeding replicates from distinct GCMC microstates using recorded seeds diversifies pocket hydration by 12.24 sites across 25 of 25 ligands (Fig. 5). That pre-perturbation diversity recovers all 9 of 9 failing edges prospectively (Table 3; Table S2).

### Hsp90 3RLP sequential water displacement and 22-window OpenFE completion

To connect microscopic water-site occupancy directly to alchemical free-energy accuracy, we mapped congeneric ligands C7 through C17 across 13 charge-neutral perturbations in Hsp90 3RLP (Fig. 6; Fig. S5; Table 3; Table S2)¹¹,²⁸. Stationary GCMC hydration partitions the congeneric series into 4 structural hydration regimes (Fig. 6). Unsubstituted pyrrolo-pyrimidine cores C7 and C8 retain all 4 pocket waters (W902, W901, W903, and HOH A6). Bicyclic expansions C9 through C13 sterically expel W902 (1.79 Å contact) and attenuate W901, whereas larger substituents C14 through C16 strip W901 completely (Fig. 6). Finally, ethyl-nitrile C17 expels W903 while anchor HOH A6 stays clear across every ligand (Fig. 6). Across the 6 structural dewetting transitions, pre-perturbation GCMC seeding shifts edge MAE by -0.96 kcal/mol and restores experimental correlation (Pearson r = 0.91; Fig. S5; Table 3).

End-state trajectory audits explain both dry dewetting failures and the single seeded outlier C13 to C17 (Fig. 6; Table S2). Throughout fixed-water Hamiltonian replica exchange, buried triad occupancy stays kinetically locked to its initial count (Spearman rho = 0.89), leaving unseeded runs artificially dry (Fig. 6). Conversely, pre-seeding W903 inside C13 traps a buried water at 1.33 Å from the incoming C17 ethyl-nitrile group (Fig. 6). Single-edge error rises sharply because trapped W903 cannot escape through the occluded receptor cavity.

Expanding ring-breaking and nitrile transformations to 22 coupling windows with SPO equilibration and soft-core thermodynamic integration separates overlap artifacts from true physical trapping (Fig. 6; Fig. S5; Table 3; Table S2). All 13 of 13 expanded tasks clear the 0.03 adjacent overlap floor (mean 0.07; Fig. S5). Soft-core thermodynamic integration aligns closely with MBAR across every expanded perturbation (Pearson r = 0.99; two-state Bennett acceptance ratio (BAR) difference 0.01 kcal/mol; Fig. 6). Across independent C13-to-C17 replicates meeting the two-sided sign-flip power floor, trapped W903 produces a reproducible 6.76 kcal/mol free-energy bias (Fig. 6; Table 3). This persistent offset confirms physical solvent trapping rather than alchemical overlap failure (Table 3). Pre-perturbation hydration protocols must therefore distinguish genuine equilibrium water retention from sterically occluded substituents that prevent runtime expulsion.

### Deposited CRY1 and CRY2 hydration networks, site-resolved GCI, and Trp399 switch

Entering Act three with calibrated tools, we restricted circadian analysis strictly to 18 of 18 deposited RCSB Protein Data Bank crystals (Fig. 7; Fig. S6; Table 4; Table S3)³¹⁻³⁷. All 6 unpublished structures were excluded before analysis (exclusion fraction 1; Table 4). Co-aligned 3D pocket renders of CRY1 7DLI (KL001) and CRY2 7V8Z (SHP656) resolve histidine-bridging anchors WA1 and WA2, secondary cleft anchor WC, and labile entrance WE (Fig. 7). Separating the large endogenous FAD cofactor cleft of 4I6G leaves non-cofactor CRY2-minus-CRY1 pocket volume statistically unresolved (-39.33 Å³; Fig. S6; Table S3). Scored separately per isoform without pooling, holo GCMC water counts vary inconclusively with cavity volume in CRY1 (Spearman rho = 0.38). Across holo CRY2 crystals, water counts show an unresolved negative trend with cavity volume (Spearman rho = -0.80; Fig. S6; Table 4). Local polar side-chain geometry and ligand functional groups thus govern equilibrium pocket hydration more strongly than raw geometric cavity volume alone.

Active-boundary titrations and coupled GPU particle-mesh Ewald benchmarks confirm sealed thermodynamics and accelerated cryptochrome insertion (Fig. 7; Fig. S1; Table 4; Table S3). Without reflective walls, short-schedule spheres leak peripheral waters at low Adams potentials (2.80 waters in CRY1; 1.58 waters in CRY2; Fig. 7). Conversely, sealed paired short and extended (B1 and B2) 44-window titrations stay monotonic across CRY1 (fraction 1.00) and CRY2 (fraction 1.00) with zero wall flux (Table 4). On holo CRY2 7V8Z, screened 52 deg SPO raises coupled PME acceptance from 0.0067% to 0.152%, an additive 0.14 % gain (Fig. 7). Screened SPO outperforms 3D cavity proposals and narrow-cone SPO-v1 while preserving stationary occupancy, whereas unscreened full-water SPO reaches 0.230% (Table 4; Table S3). Blind empty-sphere screened refill completes every CRY2 run with modest single-shot crystal F1 (Table S3). Equilibrated per-crystal holo recovery reaches 0.40 across CRY1 and 0.39 across CRY2 PDBs (registered after the data existed; Fig. 7; Table 4).

Site-resolved 44-window titrations, polarizable decompositions, and crystallographic dihedral audits connect cryptochrome hydration directly to entrance-lid mechanics (Fig. 8; Fig. S3; Fig. S7; Table 4; Table S3). Across verified B1 and B2 site titrations, inner CRY1 active-wall spheres bind more tightly than entrance site WE by -11.33 kcal/mol (Fig. 8; Table 4; Table S3). Comparing the single apo pair (CRY2 4I6E versus CRY1 6KX4), inner CRY2 sites hold fewer waters (-1.66) and bind less favorably (7.90 kcal/mol). In holo CRY2, SHP656 sterically crowds WA1 relative to TH301 (Fig. 8; Table 4; Table S3). Polarizable MACE-POLAR-1M matches UMA across leave-one-water-out (LOWO) decompositions in CRY1 (Spearman rho = 0.98) and CRY2 (Spearman rho = 0.99). Both models also align across leave-one-residue-out (LORO) pocket profiles (Fig. 8) and nonzero unsigned three-body couplings (0.36 kcal/mol CRY1; 0.46 kcal/mol CRY2; Table 4). Finally, across every deposited CRY1 and CRY2 crystal, the Trp399/Trp417 backbone stays locked in an alpha helix (Fig. S7). Meanwhile, CRY1 Trp399 side-chain rotation exceeds backbone spread by 57.10 deg across three rotamer basins (Fig. 8; Table 4). Cryptochrome pocket remodeling thus proceeds through discrete aromatic lid rotamer transitions rather than backbone unfolding.

### Modulator water displacement, orthogonal ITbM leads, and quantum dual-lead cutouts

Superposing co-crystallized cryptochrome modulators onto apo references establishes an empirical structural rule for prospective Nagoya ITbM screening (Fig. 9; Fig. 10; Fig. S8; Table 5; Table S4). Across all 16 solvated CRY1 holo-onto-apo crystal pairs, native modulators preserve histidine-bridging anchors WA1 and WA2 while displacing 2 to 7 labile waters (mean 4.56; Fig. 9). Across 10 CRY2 holo-onto-apo alignments (where apo CRY2 4I6E and 7D0N lack modeled inner WA1/WA2 waters), all 5 7D0N pairs displace 2 entrance waters (Fig. 9; Table 4). We docked the Uni-pKa-protonated Nagoya ITbM library into CRY1 7DLI, CRY2 7EJ9, and CRY2 7V8Z (Table S4). Filtering poses by PoseBusters valence, the 0.85 packing cap, and neural cutout overflow quarantine yields 1,446 clean CRY1 and 2,348 clean CRY2 complexes (Table S4). Top-docked subsets (141 CRY1 and 285 CRY2 poses) received consensus MACE-POLAR-1M and UMA 5.0 Å cutout evaluation, while remaining poses received deterministic water-count fallbacks (Fig. 9). Both clean cohorts exhibit positive ProLIF crystal contact mimicry (0.23 CRY1; 0.28 CRY2; Table S4). Crucially, two-tier hydrated 5.0 Å cutout-or-fallback gain (dry minus wet positive favorable) is orthogonal to ProLIF mimicry across CRY1 (Spearman rho = -0.0085) and CRY2 (Spearman rho = -0.02; Fig. 9; Table 5).

Ranking each physical observable separately without arbitrary composite weights nominates fully listed single-isoform and dual-isoform scaffolds (Fig. 9; Fig. 10; Fig. S8; Table 5; Table S4). Compared against deposited modulators KL001, KL044, KL201, TH301, SHP656, and SHP1703, nominated leads share substantial homologous ProLIF contacts (0.38 CRY1; 0.40 CRY2) and 3D Gaussian shape overlap (Fig. 9; Table S4). CRY1 single-isoform leaders comprise network scaffolds ITBM-05169 (+43.15 kcal/mol) and ITBM-32191, ProLIF mimic ITBM-07761 (0.67), and labile leader ITBM-31109 (Fig. 9). CRY2 single-isoform leaders comprise network and labile scaffolds ITBM-12687 (+35.16 kcal/mol) and ITBM-33046 alongside ProLIF mimic ITBM-06939 (0.65; Fig. 9). Every top-10 compound across all single-isoform axes is listed in rank order in Table 5 and Table S4 and rendered in Fig. S8. Presenting each physical ranking axis independently lets experimentalists test hydration-stabilized scaffolds alongside classical contact mimics without composite weighting bias.

Parameter-free worst-axis rank minimax nominates 10 dual-isoform Pareto scaffolds: ITBM-13188, ITBM-12395, ITBM-04960, ITBM-12844, ITBM-31978, ITBM-31624, ITBM-13296, ITBM-14082, ITBM-15966, and ITBM-18453 (Fig. 10; Table 5; Table S4). Several dual candidates initially carried discrete water-count fallbacks prior to full neural scoring (Table S4). We therefore evaluated signed wet ligand-pocket interaction energy (negative favorable, positive steric clash) via float64 MACE-POLAR-1M and UMA 5.0 Å cutouts on ITBM-13188, ITBM-15966, and ITBM-18453 (Fig. 10; Table 5). Polarizable cutouts confirm favorable rigid CRY1 7DLI wet binding for ITBM-13188 (-42.92 kcal/mol) and ITBM-18453 (-44.43 kcal/mol). However, transferring those 7EJ9-docked poses into compact rigid CRY2 7V8Z exposes severe steric clashes (+2545.35 kcal/mol and +762.76 kcal/mol; Fig. 10). Conversely, ITBM-15966 achieves favorable wet binding in rigid CRY2 7V8Z (-51.77 kcal/mol beside crystal SHP656 at -57.77 kcal/mol). Simultaneously, polarizable scoring exposes a rigid CRY1 7DLI overlap (+1221.57 kcal/mol) masked behind its water-count fallback (Fig. 10). Supermolecular half-cell controls confirm zero non-periodic boundary leakage and tight cross-potential parity across both dual-lead cutout sets (Table S4). Explicit quantum-trained cutout evaluation therefore acts as an essential steric filter before committing dual-isoform candidates to synthesis or extended dynamics.

### Explicit-solvent dynamics and rigid-pocket BEDROC20 size-confound disclosure

We next evaluated dynamic pose stability and conserved anchor hydration across 58 explicit-water cryptochrome trajectories (Fig. 11; Table 5; Table S5). Unrestrained paired runs selected the top 5 size-normalized combined CNN-and-hydration docking leads per isoform: CRY1 7DLI (ITBM-12463, ITBM-12774, ITBM-07686, ITBM-26136, ITBM-15608) and CRY2 (ITBM-15704, ITBM-32987, ITBM-09932, ITBM-13863, ITBM-11435; Fig. 11). The cohort also includes crystal controls KL001 and SHP656 alongside C-alpha-restrained 27.5 ns runs of top multi-crystal docking scaffolds ITBM-14823, ITBM-00155, and ITBM-14400 (Fig. S8; Table S5). All 30 of 30 CRY1 trajectories and all 28 of 28 CRY2 trajectories preserve whole-protein geometry without periodic boundary artifacts (Table S5). Across both paralogs, bound complexes sustain high WA1 and WA2 anchor occupancy (0.90 CRY1; 0.67 CRY2) and retain initial ProLIF receptor contacts (0.30 CRY1; 0.43 CRY2; Fig. 11). Mean raw ligand heavy-atom RMSD is 3.09 Å in CRY1 and 1.87 Å in CRY2 (Fig. 11; Table 5). Both paralogs stay well below atom-permuted controls by 3.04 Å in CRY1 and 3.98 Å in CRY2 (Table S5). Starting from completely emptied pocket spheres, coupled SPO-GCMC refills and retains WA1 and WA2 anchors across unrestrained CRY1 (0.84) and CRY2 (0.62) runs (Fig. 11). In unsealed plain dynamics, bulk solvent refills dry-start pockets during equilibration (Table S5). Paired SPO-minus-dry ProLIF retention (0.07 CRY1; 0.05 CRY2) and ligand RMSD differences therefore cross zero (Fig. 11; Table S5). Spontaneous bulk water entry through flexible cryptochrome entrance loops equilibrates unsealed pockets rapidly, whereas active-wall confinement remains essential during chemical-potential titrations.

Unrestrained empty-sphere SPO-GCMC and pre-hydrated dynamics next tested dual candidates ITBM-13188, ITBM-15966, and ITBM-18453 across both paralogs (Fig. 11; Table 5; Table S5). Evaluated alone on the dual subset, exact sign-flip tests stay below the minimum unit floor required for significance (Table S5). Combined per isoform without cross-paralog pooling, empty-sphere SPO-GCMC refills WA1 and WA2 across CRY1 (0.87) and CRY2 (0.73) while matching pre-hydrated occupancy (Table S5). Dynamic trajectories confirm our polarizable cutout filter: ITBM-13188 stays bound in CRY1 yet exits compact CRY2, whereas ITBM-15966 holds CRY2 yet shifts in CRY1 (Table 5). Conversely, compact dual candidate ITBM-18453 relaxes its moderate rigid CRY2 overlap and remains stably bound across both CRY1 and CRY2 (Table 5; Table S5).

Finally, retrospective virtual-screening benchmarks using Boltzmann-enhanced early-recognition discrimination (BEDROC20) and area under the receiver operating characteristic curve (AUROC) disclose why molecular size dominates rigid-pocket ranking (Fig. 12; Fig. S9; Table 5; Table S6). Across 8 holo CRY1 crystals, standalone unrelaxed cutout-or-fallback gain scores near the shuffled null (0.11) and trails dry GNINA convolutional neural-network (CNN) docking (0.62; Fig. 12; Table S6). Crucially, ranking solely by positive heavy-atom count reaches 0.94 (registered after the data existed) and beats dry GNINA in every CRY1 crystal (difference -0.32; registered after the data existed; Fig. 12). Similarly, 5-crystal CRY2 holo AUROC favors dry CNN docking (0.89) over standalone cutout gain (0.58; Fig. 12; Fig. S9). In CRY1 (3 of 8 holo PDBs rotating Trp399) and CRY2 (3 of 5 holo PDBs near Trp417), bulky co-crystallized activators exceed our 0.85 rigid packing cap (Fig. 12). Our orthogonal ITbM nominations therefore represent mechanism-specific prospective hypotheses rather than enrichment-fitted filters.

## Discussion

Uniting grand-canonical sampling, multi-target benchmarks, and cryptochrome discovery clarifies where explicit hydration succeeds and where approximations bind¹⁰,¹¹,²⁶. In Act one, coupled chemical-potential replica exchange eliminates single-walker metastable trapping across adjacent Adams windows. Dual thermodynamic-integration and 1D MBAR estimators simultaneously confirm partition-function accuracy across analytical and protein titrations. Isolated single-walker sweeps routinely stall inside bistable occupancy wells when cooperative hydrogen-bond networks nucleate or empty abruptly across narrow chemical-potential intervals. Swapping configurations across adjacent Adams states lets high-potential hydrated microstates relax continuously into low-potential windows without breaking detailed balance. Reflective active sphere walls stop unphysical low-potential bulk inflow across open grooves such as TAF1(2) without perturbing enclosed pockets. Permeable bulk spheres reproduce TIP3P density across 3 nonbonded engines, while fixed-volume boxes buffer large occupancy shifts via bulk compression. Dynamically screened 6D SPO-GCMC then accelerates water insertion inside crowded hydrogen-bonded networks while preserving exact Metropolis-Hastings balance and closing bidirectional EV-A71 HS001 hysteresis²⁰,²¹. Screening out solute-clashing voxels before orienting water dipoles within chiral octahedral cones concentrates proposals into physically viable cavities while maintaining an ergodic uniform Haar floor. Extended uniform titrations fail to close EV-A71 HS001 hysteresis even at longer sampling budgets, proving that orientational steering is essential.

Act two establishes practical operational criteria for deploying grand-canonical hydration in structure-based design and alchemical free-energy campaigns⁵⁴⁻⁵⁷. Across holo PLA15, Hsp90 3RLP, EV-A71 2A, and cross-check cohorts, grand-canonical placement consistently outperforms accessible-volume random draws. It also matches pre-solvated molecular dynamics whenever bulk solvent channels remain unobstructed. Across published Water-Set perturbations and our congeneric Hsp90 series, pre-perturbation GCMC seeding rescues structural dewetting transitions and stripped labile bridges. Conversely, fixed-water Hamiltonian exchange locks initial buried water counts throughout nanosecond coupling windows. Indiscriminate water seeding introduces sampling variance across intact BRD4 channels and biases Hsp90 C13 to C17 when pre-seeded W903 clashes against ethyl-nitrile C17. Expanding ring-breaking and nitrile perturbations to 22 windows with soft-core thermodynamic integration and MBAR concordance resolves overlap doubts. That expanded test proves that the C13-to-C17 offset arises from physical kinetic water trapping rather than phase-space overlap failure. Equally important, EV-A71 forensics prove that retrospective outlier pruning and exploratory inverse-spread weighting fail random-removal and permutation controls. Instead, seeding replicates from distinct GCMC microstates with recorded random seeds resolves failing edges prospectively. Pre-perturbation ensemble diversity thus replaces arbitrary post-data graph edits with a reproducible physical protocol.

Cross-potential comparisons between polarizable MACE-POLAR-1M and UMA delineate explicit quantum-informed pocket hydration from continuum and cryogenic artifacts²⁶,²⁷,⁴⁹. On explicit hydrated Hsp90 and cryptochrome cutouts without implicit solvent, both neural potentials concur across LOWO, LORO, and water-triad interaction energies. Both models also resolve nonzero unsigned three-body magnitudes absent in fixed-charge force fields. Many-body polarization strengthens cooperative hydrogen-bond chains bridging polar receptor side chains and bound heterocycles, whereas pairwise point-charge potentials must absorb induction into static effective dipoles. Combining polarizable potentials with fixed-charge OBC2 Born radii degrades static Hsp90 ranking relative to MM/OBC2 because standard radii target fixed partial charges⁵²,⁵³. Explicit pocket cutouts or full periodic solvation should therefore be preferred whenever evaluating polarizable machine-learning potentials on buried hydration networks. Likewise, cryogenic X-ray B-factors track UMA interaction strength on persistent EV-A71 sites HS004 and HS009 yet lose rank correlation across heterogeneous crystal cohorts⁵⁰,⁵¹,⁵⁸,⁵⁹. Flash-cooling solvent contraction, lattice refinement restraints, and static positional disorder confound cross-crystal thermal comparisons even after alpha-carbon normalization.

In Act three, applying these calibrated methods across 18 strictly deposited CRY1 and CRY2 crystals links circadian pocket hydration directly to prospective ligand selection³⁸,⁶⁰,⁶¹. Both paralogs preserve histidine-bridging anchors WA1 and WA2 alongside secondary cleft anchor WC, while modulators selectively displace labile entrance waters near rotating Trp399⁶²⁻⁶⁴. In coupled CRY2 7V8Z PME benchmarks, screened SPO shifts finite-trajectory occupancy slightly below uniform insertion (Table S3) because uniform PME stalls kinetically over finite trajectories. Across clean CRY1 and CRY2 poses, two-tier cutout-or-fallback stabilization and ProLIF contact mimicry are empirically orthogonal. Ranking each physical axis separately therefore preserves distinct mechanistic hypotheses without arbitrary composite weights. Furthermore, evaluating float64 MACE-POLAR-1M and UMA cutouts on the dual-isoform leads carrying single-isoform neural scores (ITBM-13188, ITBM-15966, and ITBM-18453) proves essential before synthesis. Polarizable cutouts expose severe cross-crystal clashes when transferring 7EJ9-selected ITBM-13188 and ITBM-18453 into compact CRY2 7V8Z. They simultaneously uncover a fallback-masked rigid CRY1 7DLI clash for ITBM-15966 while confirming its favorable fit in CRY2 7V8Z⁶⁵,⁶⁶. Unrestrained explicit-solvent trajectories confirm those cutout predictions directly, ejecting clashing cross-crystal poses while relaxing compact ITBM-18453 stably inside both paralogs. Remaining dual-fallback candidates such as ITBM-12395 and ITBM-04960 likewise require cross-crystal float64 cutout checks and explicit-solvent relaxation before synthesis.

Finally, our retrospective BEDROC20 and AUROC disclosure explains why rigid self-docking benchmarks reward molecular size over local water-cutout energetics⁶⁷⁻⁷². Co-crystallized activators carry more heavy atoms than compact decoys, rotating CRY1 Trp399 or packing against CRY2 Trp417 past our rigid packing cap. Positive heavy-atom count alone therefore tops rigid CRY1 BEDROC20, whereas local water-cutout scores omit full receptor-ligand dispersion and induced-fit lid reorganization. Disclosing this molecular-size confound separates retrospective rigid-crystal enrichment artifacts from genuine prospective lead optimization inside flexible circadian pockets. Pairing explicit-solvent grand-canonical dynamics with cellular circadian period, thermal-shift, and co-crystallization assays across our ITbM nominations will test each mechanism directly³¹,³⁶. Co-crystal diffraction alongside isoform-selective period lengthening or shortening readouts will directly resolve conserved anchor retention, entrance-water expulsion, and Trp399 rotamer selection.

## Conclusion

This three-act study establishes an open-source grand-canonical and polarizable neural-network workflow from sampling physics and multi-target benchmarks to CRY1 and CRY2 lead discovery. In Act one, coupled chemical-potential replica exchange restores monotonic hydration isotherms (35 of 35 adjacent pairs) and expanded SPO-GCMC closes bidirectional EV-A71 HS001 hysteresis (-0.78 kcal/mol). In Act two, grand-canonical placement beats accessible random controls on 10 of 12 holo PLA15 crystals. Water-aware protocols also lower ligand RMSE across 7 of 8 published Water-Set targets. Pre-perturbation water seeding rescues Hsp90 dewetting correlations (Pearson r = 0.91), while 13 of 13 expanded OpenFE tasks clear phase-space overlap floors. In Act three, cryptochrome titrations confirm tighter inner CRY1 anchors over entrance WE (-11.33 kcal/mol) alongside orthogonal two-tier ITbM cutout-or-fallback and ProLIF axes (Spearman rho = -0.0085). Explicit trajectories simultaneously confirm blind empty-sphere WA1 and WA2 refilling (0.84).

Explicit operational boundaries frame immediate methodological and experimental priorities. Active-wall titrations restrain protein backbones around single crystal templates, while blind single-shot holo water F1 stays below equilibrated multi-seed recovery. Integrating flexible loop and side-chain sampling directly into sealed grand-canonical titrations will address coupled hydration and conformational reorganization simultaneously. Single-frame polarizable OBC2 rescoring trails fixed-charge MM/OBC2, and molecular size dominates rigid CRY1 BEDROC20 enrichment. Developing multipole-consistent implicit solvation models or explicit ensemble free-energy rescoring will remain important for rapid polarizable virtual screening. Moreover, unrelaxed polarizable cutouts and unrestrained trajectories confirm that ITBM-13188 fits CRY1 7DLI yet exits compact CRY2 7V8Z. Conversely, ITBM-15966 holds CRY2 7V8Z yet rearranges in CRY1 7DLI, whereas compact ITBM-18453 relaxes stably inside both paralogs.

Prospective circadian luminescence, thermal-shift, and X-ray co-crystallization assays should test single-isoform leaders ITBM-05169, ITBM-32191, ITBM-07761, ITBM-31109, ITBM-12687, ITBM-33046, and ITBM-06939. Assays should also test cutout-audited dual leads ITBM-15966, ITBM-13188, and ITBM-18453 alongside fallback-ranked ITBM-12395 and ITBM-04960 (after float64 cutout checks). Explicit-solvent dynamic leads ITBM-12774, ITBM-07686, ITBM-09932, ITBM-14823, ITBM-00155, and ITBM-14400 complete the experimental test cohort.

## Methods

**Benchmark cohorts and crystallographic preparation.** Crystallographic water recovery evaluated paired holo PLA15 (12 qualifying receptors across 90 runs; 3 zero-water structures excluded), Hsp90 3RLP (8 co-crystallized complexes for water F1; all 11 congeneric ligands C7 to C17 for NNP/OBC2 rescoring and OpenFE), OpenBind EV-A71 2A (32 crystals), and 14 protein-ligand benchmark receptors²⁰,²⁹,⁷³. Those 14 crystal benchmark receptors ran with free and frozen ligands at 1.4 Å Hungarian matching tolerance. In EV-A71 2A trajectories, persistent sites HS004 and HS009 retained single water molecules (at most 1.2 distinct water IDs; 494 to 699 median frames). Rapidly exchanging dynamic sites showed median residence times of 5 frames or less. Quantum-mechanical cross-potential parity on 15 PLA15 protein-ligand active-site systems compared MACE-OFF23 medium, OrbMol-v2, and UMA on intact and 6 Å truncated geometries²⁶,²⁷,⁴⁸,⁴⁹. Polarizable MACE-POLAR-1M versus UMA parity evaluated hydrated Hsp90 complexes and cryptochrome pockets. Normalized water B-factors ($z_B$) subtracted protein alpha-carbon means and divided by alpha-carbon standard deviations to remove resolution scaling⁵⁰,⁷⁴. For mammalian cryptochromes, we admitted strictly 18 deposited RCSB PDB structures at 2.85 Å resolution or better. This cohort comprises 10 CRY1 crystals (apo 6KX4 and 7D0M; holo 6KX5, 6KX6, 6KX7, 6LUE, 7D19, 7D1C, 7DLI, and 7WVA) and 8 CRY2 crystals (apo 4I6E and 7D0N; FAD cofactor 4I6G at 758.6 Å³; holo 4MLP, 6KX8, 7EJ9, 7V8Y, and 7V8Z). Apo and small-molecule pocket volume averages separate cofactor complex 4I6G so matched modulator volumes compare directly. All 6 unpublished structures were quarantined prior to scoring. Receptors were protonated at pH 7.0 with PROPKA3, parameterized with AMBER ff14SB and TIP3P water, and equilibrated for 1.0 ns at 300 K⁷⁵,⁷⁶.

**ITbM docking, filtering, ProLIF, and 3D shape.** Prospective screening docked 34,447 Nagoya ITbM compounds into CRY1 7DLI, CRY2 7EJ9, and CRY2 7V8Z pockets³¹,⁷⁷. Compounds were protonated at pH 7.4 with Uni-pKa⁷⁸ and docked flexibly with GNINA convolutional neural-network (CNN) scoring¹³. Top-ranked geometries passed PoseBusters valence checks³⁹, respected packing fraction 0.85, and underwent ECFP4 Butina clustering at cutoff 0.30⁷⁹,⁸⁰. Receptor-ligand fingerprints against co-crystal modulators KL001, KL044, KL201, TH301, SHP656, and SHP1703 used ProLIF Tanimoto similarity across polar, hydrophobic, aromatic, halogen, and ionic bits³⁸. Three-dimensional shape overlap computed Gaussian heavy-atom grid Tanimoto similarity in the co-aligned pocket frame alongside 100 Å shifted negative controls. Neural-evaluated top-docked poses exceeding $|\Delta E_{\text{gain}}(L)| >$ 50 kcal/mol (34 steric clashes) were quarantined. Filtering leaves 1,446 clean CRY1 and 2,348 clean CRY2 complexes. Retained clean poses with negative $\Delta E_{\text{gain}}(L)$ down to -42.89 kcal/mol represent water-destabilized geometries within the 50 kcal/mol non-overflow bound. Within these clean cohorts, top-docked Butina cluster representatives (141 CRY1 and 285 CRY2 poses) ran consensus MACE-POLAR-1M and UMA 5.0 Å unrelaxed cutout scoring. Explicit float64 MACE-POLAR-1M and FP32 UMA cutouts also audited dual candidates ITBM-13188, ITBM-15966, and ITBM-18453 in CRY1 7DLI and CRY2 7V8Z. Remaining clean poses (1,305 CRY1 and 2,063 CRY2) received a deterministic water-count fallback $\Delta E_{\text{fb}} = 0.15 \times \min(4, \max(0, n_{\text{ret}} - 2))$ spanning 0.00 to 0.60 kcal/mol from retained pocket waters $n_{\text{ret}}$.

**Screened 6D SPO-GCMC insertion proposals.** Standard grand-canonical insertion acceptance depends on excess chemical potential $\mu_{\text{ex}}$ and open cavity probability¹⁸,¹⁹,²¹. In Spatial-Polar Orientational (SPO) GCMC (Fig. 3), oxygen proposals sample clipped cubic cavity voxels of spacing $h=$ 1.25 Å inside sphere radius $R_{\text{GCMC}}$. Dynamic voxel weights exclude solute and active water neighborhoods, giving continuous positional density $q_{\text{pos}}(\mathbf{r})=p_{\text{cell}}/V_g$ with clipped sphere-intersected voxel volume $V_g \le h^{3}$ ($V_g=h^{3}$ for interior cells).

Water orientations $\Omega$ sample Boltzmann-weighted geodesic cones of half-angle $\theta_c$ around 24 chiral octahedral rotations $\{R_m\}_{m=1}^{24}$²⁵,⁸¹. The orientational density $q_{\text{rot}}(\Omega\mid\mathbf{r})$ mixes these cones with an adaptive uniform Haar floor $f_{\text{floor}}$ over $SO(3)$ volume $8\pi^{2}$:

$$q(\mathbf{r}, \Omega) = q_{\text{pos}}(\mathbf{r}) \, q_{\text{rot}}(\Omega \mid \mathbf{r}) = \frac{p_{\text{cell}}}{V_g} \, \frac{1}{8\pi^{2}} \left[ f_{\text{floor}} + (1 - f_{\text{floor}}) \sum_{m=1}^{24} \frac{w_m \, \mathbb{I}(\theta_m \le \theta_c)}{V_{\text{cone}}(\theta_c)} \right],$$

where $q(\mathbf{r},\Omega)$ is 6D proposal density in $\text{\AA}^{-3}\,\text{rad}^{-3}$ at coordinate $\mathbf{r}$ and orientation $\Omega$ with normalized cell probability $p_{\text{cell}}$ and floor $f_{\text{floor}}$. Here $w_m$ is the tempered Boltzmann weight for rotation $R_m$, $\mathbb{I}$ is the cone indicator, and $\theta_m$ is geodesic angle to $R_m$. Normalized cone Haar measure equals $V_{\text{cone}}(\theta_c)=(\theta_c-\sin\theta_c)/\pi$. Here $\gamma_{\text{wat}}$ scales active-water electrostatic and steric attenuation inside voxel probability $p_{\text{cell}}$ and normalized cone weights $\sum_m w_m = 1$. Screened SPO-v2 ($\gamma_{\text{wat}}=$ 0.25) and full-water SPO ($\gamma_{\text{wat}}=$ 1.0) use $\theta_c=$ 52 deg and floor 0.12, whereas SPO-v1 ($\gamma_{\text{wat}}=$ 0.0) uses 35 deg.

Detailed balance under OpenMM particle-mesh Ewald moves⁷⁶ computes insertion acceptance $\alpha_{\text{ins}}$ from sphere count $N$, enhancement factor $\Lambda$, and Adams parameter $B$:

$$\alpha_{\text{ins}} = \min\!\left(1, \; \frac{1}{(N + 1) \, \Lambda} \exp\!\left(B - \beta \, \Delta U\right)\right), \qquad B = \beta \mu_{\text{ex}} + \ln\!\left(\frac{\langle N_{\text{bulk}} \rangle \, V_{\text{GCMC}}}{V_{\text{box}}}\right),$$

where $\alpha_{\text{ins}}$ is dimensionless insertion acceptance probability for $N$ current sphere waters. The enhancement factor relative to uniform $1/(V_{\text{GCMC}}8\pi^{2})$ equals $\Lambda=V_{\text{GCMC}}8\pi^{2}q_{\text{pos}}(\mathbf{r})q_{\text{rot}}(\Omega\mid\mathbf{r})$ ($\Lambda=1$ when uniform). Deletion from an $N$-water sphere evaluates $\Lambda$ on the $(N-1)$-water cavity state excluding the target water. It applies reverse factor $\min(1, (N\Lambda)\exp(\beta\Delta U_{\text{ins}}-B))$ with insertion difference $\Delta U_{\text{ins}}=U_N-U_{N-1}$ to preserve exact microscopic reversibility. Here $\beta=1/(k_B T)$ is inverse thermal energy in mol/kcal at $T=$ 300 K, and $\Delta U$ is insertion potential-energy change in kcal/mol. The dimensionless Adams parameter $B$ links excess chemical potential $\mu_{\text{ex}}=$ -6.09 kcal/mol, sphere volume $V_{\text{GCMC}}$, pure-bulk box volume $V_{\text{box}}$, and pure-bulk occupancy $\langle N_{\text{bulk}}\rangle$ ($V_{\text{std}}=V_{\text{box}}/\langle N_{\text{bulk}}\rangle=$ 30.345 Å³).

**Active-boundary GCI integration.** Integrating occupancy $\langle N(B)\rangle$ across 44 coupled windows yields hydration free energy between occupancies $N_{\text{a}}$ and $N_{\text{b}}$²⁴,⁴¹. A non-permeable soft wall at $r_{\text{GCMC}}=$ 4.29 Å confines solvent across Adams span $B_{\text{a}}$ to $B_{\text{b}}$:

$$\Delta G_{\text{hyd}}(N_{\text{a}} \to N_{\text{b}}) = -k_B T \int_{B_{\text{a}}}^{B_{\text{b}}} \langle N(B) \rangle \, dB + k_B T \left( N_{\text{b}} B_{\text{b}} - N_{\text{a}} B_{\text{a}} \right) - \Delta G_{\text{id}}(N_{\text{a}} \to N_{\text{b}}),$$

where $\Delta G_{\text{hyd}}$ is network hydration free energy in kcal/mol and $k_B T$ is thermal energy in kcal/mol. The bulk-transfer reference term equals $\Delta G_{\text{id}}(N_{\text{a}}\to N_{\text{b}})=k_B T(N_{\text{b}}-N_{\text{a}})B_{\text{equil}}$ in kcal/mol. Equilibrium Adams values equal $B_{\text{equil}}=$ -8.04 at 4.0 Å, -7.83 at 4.29 Å, and -5.29 at 10.0 Å. Site-resolved cryptochrome B1 schedules ran 100 cycles with 1,000 MD steps and 200 GCMC attempts. Paired B2 schedules ran 100 cycles with 2,500 MD steps and 400 GCMC attempts. Multi-engine bulk TIP3P density verification tested an 8.0 Å permeable sphere inside a 30.0 Å constant-volume box. Runs compared 12.0 Å switched Loch, 10.0 Å dispersion-corrected grand, and 7.5 Å Loch at -6.09 kcal/mol and -5.50 kcal/mol.

**Polarizable MACE-POLAR-1M and UMA decompositions.** Signed wet ligand-pocket interaction energy equals $\Delta E_{\text{wet}}(L)=E(PL\mathbf{W})-E(P\mathbf{W})-E(L)$ (negative attractive, positive steric clash), while dry cutout interaction equals $\Delta E_{\text{dry}}(L)=E(PL)-E(P)-E(L)$. Hydrated cutout stabilization gain equals $\Delta E_{\text{gain}}(L)=\Delta E_{\text{dry}}(L)-\Delta E_{\text{wet}}(L)$, so positive $\Delta E_{\text{gain}}(L)$ signifies favorable water-network stabilization relative to the dry cutout. Single-water stabilization around receptor $P$ and ligand $L$ removes water $W_k$ from cluster $\mathbf{W}$ via leave-one-water-out (LOWO) differences²⁶,²⁷:

$$\Delta E_{\text{LOWO}}(W_k) = E(P L \mathbf{W}) - E(P L \mathbf{W}_{-k}) - E(W_k),$$

where $\Delta E_{\text{LOWO}}(W_k)$ is single-water binding strength in kcal/mol around receptor $P$ and ligand $L$. Here $\mathbf{W}_{-k}$ removes water $W_k$, and $E$ is neural-network energy in kcal/mol. Subtracting the ligand-absent complex difference and dimer energy $\Delta E_{\text{int}}(L,W_k)=E(LW_k)-E(L)-E(W_k)$ yields three-body coupling $\Delta_{\text{tb}}E(W_k)$:

$$\Delta_{\text{tb}} E(W_k) = \left[E(P L \mathbf{W}) - E(P \mathbf{W})\right] - \left[E(P L \mathbf{W}_{-k}) - E(P \mathbf{W}_{-k})\right] - \Delta E_{\text{int}}(L, W_k),$$

where $\Delta_{\text{tb}}E(W_k)$ is cooperative three-body energy in kcal/mol around receptor $P$ and ligand $L$. Here $E(P\mathbf{W})$ and $E(P\mathbf{W}_{-k})$ are ligand-absent energies, and $\Delta E_{\text{int}}(L,W_k)$ is dimer energy. In hydrated pocket cutouts, this expression evaluates pair-isolated three-body coupling with spectator waters $\mathbf{W}_{-k}$ retained in both leave-one-water-out states. Separate fixed-charge versus polarizable benchmarks also evaluate isolated three-body triads via full inclusion-exclusion. Fixed-charge pairwise models give $\Delta_{\text{tb}}E_{\text{MM}}(W_k)=$ 0 identically, whereas polarizable models verify nonadditive cooperativity within 0.05 kcal/mol at 100 Å separation. Leave-one-residue-out (LORO) scans evaluate all 26 homologous pocket residues identically.

**RBFE protocols, hysteresis closure, packing, BEDROC, and MD stability.** Published water-set, EV-A71 2A (32 ligands), and Hsp90 3RLP (13 edges) perturbations ran under OpenFE 1.10.0¹¹,⁴⁰,⁸². Simulations used AMBER ff14SB, OpenFF 2.2.0 AM1-BCC, 4.0 fs timestep, and 11 (22 for ring-breaking and nitrile completion) windows for 6.0 ns per window. EV-A71 hysteresis compared permeable 36-window 80-cycle uniform sweeps against expanded permeable 44-window 240-cycle guided 6D SPO sweeps (3.67-fold sampling). An extended uniform control ran 320 cycles across the identical 44 windows (1.60 ns per window; 70.4 ns total). Expanded runs used a 4.0 Å sphere, 52 deg cones, $\gamma_{\text{wat}}=$ 1.0, and a 0.12 Haar floor, measuring wet ($\Delta G_{\text{hyd}}^{\text{wet}}$) minus dry ($\Delta G_{\text{hyd}}^{\text{dry}}$) paths:

$$\Delta G_{\text{hyst}} = \Delta G_{\text{hyd}}^{\text{wet}} - \Delta G_{\text{hyd}}^{\text{dry}},$$

where $\Delta G_{\text{hyst}}$ is bidirectional convergence error in kcal/mol. Pocket packing fraction $f_{\text{pack}}$ divides ligand van der Waals volume $V_{\text{vdW}}(L)$ (11.20 Å³ mean per heavy atom) by cavity volume $V_{\text{cav}}(P)$:

$$f_{\text{pack}} = \frac{V_{\text{vdW}}(L)}{V_{\text{cav}}(P)},$$

where $f_{\text{pack}}$ is dimensionless packing fraction of ligand $L$ inside receptor cavity $P$, with volumes $V_{\text{vdW}}(L)$ and $V_{\text{cav}}(P)$ in Å³. Retrospective early recognition across 8 CRY1 crystals evaluates Boltzmann-enhanced discrimination at exponent $\alpha=$ 20⁸³:

$$\mathrm{BEDROC}_{\alpha} = \frac{\sum_{i} \exp(-\alpha r_i / N_{\text{tot}})}{\frac{n_a}{N_{\text{tot}}}\left(\frac{1 - \exp(-\alpha)}{\exp(\alpha / N_{\text{tot}}) - 1}\right)} \, \frac{R_a \sinh(\alpha / 2)}{\cosh(\alpha / 2) - \cosh(\alpha / 2 - \alpha R_a)} + \frac{1}{1 - \exp(\alpha (1 - R_a))},$$

where $\mathrm{BEDROC}_{\alpha}$ is Boltzmann-enhanced discrimination at exponent $\alpha$, and $n_a$ actives at ranks $r_i$ among $N_{\text{tot}}$ ligands give active ratio $R_a=n_a/N_{\text{tot}}$. Within each of 8 holo CRY1 crystals (127 Butina clusters) and 5 holo CRY2 crystals (123 Butina clusters, scored by within-crystal AUROC), deposited co-crystal activators define $n_a$ actives against docked ITbM decoys. On holo CRY2 7V8Z, multi-seed water-cluster AUROC likewise ranks 112 GCMC occupancy clusters across 2 seeds against deposited crystal waters. All 58 explicit-water trajectories combine 48 unrestrained 5.0 ns runs (24 two-seed empty-sphere refill plus 24 paired hydrated-versus-dry plain MD across 12 complexes: top 5 size-normalized combined CNN-and-hydration docking leads plus 1 crystal control per isoform, including CRY1 rank-1 ITBM-12463) with 10 C-alpha-restrained 27.5 ns runs of top-3 multi-crystal docking scaffolds ITBM-14823, ITBM-00155, and ITBM-14400. Additional unrestrained dual-lead runs (12 trajectories) paired 27.5 ns empty-sphere SPO-GCMC against 25.0 ns pre-hydrated dynamics on ITBM-13188, ITBM-15966, and ITBM-18453. Trajectories track mean anchor occupancy $\bar{p}_{\text{WA}}$ within $r_{\text{cut}}=$ 1.4 Å over $N_f$ frames:

$$\bar{p}_{\text{WA}} = \frac{1}{2 N_f} \sum_{t} \left[ \mathbb{I}(d_{\text{WA1},t} \le r_{\text{cut}}) + \mathbb{I}(d_{\text{WA2},t} \le r_{\text{cut}}) \right],$$

where $\bar{p}_{\text{WA}}$ is mean anchor occupancy and $\mathbb{I}$ is the binary indicator. Here $d_{\text{WA1},t}$ and $d_{\text{WA2},t}$ are frame-$t$ distances within $r_{\text{cut}}$ over $N_f$ frames⁸⁴.

## Figure Legends

**Fig. 1 | Open-source grand-canonical pocket hydration, validation benchmarks, and direct-observation CRY1 and CRY2 lead-discovery workflow.** Conceptual three-act workflow progressing from grand-canonical sampling physics to multi-target benchmarks and mammalian CRY1 and CRY2 discovery. Act one combines active-boundary chemical-potential exchange with dynamically screened 6D Spatial-Polar Orientational insertion. Act two validates crystallographic water recovery, polarizable energetics, and relative binding free energies across published protein cohorts. Act three screens 18 deposited cryptochrome PDB crystals and the 34,447-compound Nagoya ITbM library.

![Fig. 1](results/figs/F1_open_source_water_workflow.png)
<!-- caption sidecar: results/figs/F1_open_source_water_workflow.commentary.md -->

**Fig. 2 | Coupled Adams replica exchange, active titration boundaries, and enclosed versus open-groove pocket geometry.** Panel a compares adjacent window-pair monotonicity between coupled Adams replica exchange (35 of 35) and 9 single-walker sweeps. Panel b contrasts permeable versus reflective active-wall titration isotherms across open-groove TAF1(2) 5I1Q and enclosed Hsp90 3RLP. Panel c plots permeable-minus-confined hydration free-energy shifts across Hsp90 C9 (-0.09 kcal/mol), Thrombin 2ZFF (-2.29 kcal/mol), and TAF1(2) (-31.32 kcal/mol). Panels d and e pair 3D pockets and 2D ligands for enclosed Hsp90 C7 and open TAF1(2) 67C.

![Fig. 2](results/figs/F2_active_gci_rex_and_boundaries.png)
<!-- caption sidecar: results/figs/F2_active_gci_rex_and_boundaries.commentary.md -->

**Fig. 3 | Dynamically screened 6D Spatial-Polar Orientational insertion mechanism, continuum acceptance, and EV-A71 HS001 hysteresis closure.** Panel a depicts open versus solute-clashing 1.25 Å cubic cavity voxels. Panel b contrasts 24-rotation octahedral dipole cones inside 52 deg screened (gamma 0.25) versus 35 deg SPO-v1 (gamma 0.0) cones. Panel c summarizes exact Metropolis-Hastings proposal cancellation. Panel d compares continuum 6D acceptance across 16 pocket water states (1.15 % screened gain over uniform). Panel e compares EV-A71 HS001 wet-minus-dry hysteresis across short uniform (-5.75 kcal/mol), extended 70.4 ns uniform (-3.36 kcal/mol), short SPO (-1.47 kcal/mol), and 52.8 ns SPO (-0.78 kcal/mol) schedules. Panel f pairs the 3D EV-A71 HS001 two-water pocket with the 2D structure of ligand x7259a.

![Fig. 3](results/figs/F3_spo_gcmc_mechanism_and_ev71_hysteresis.png)
<!-- caption sidecar: results/figs/F3_spo_gcmc_mechanism_and_ev71_hysteresis.commentary.md -->

**Fig. 4 | Holo PLA15, Hsp90 3RLP, and EV-A71 2A crystallographic water recovery F1, 3D overlays, and UMA stability.** Panel a compares holo SPO-GCMC, pre-solvated molecular dynamics, and accessible-volume random water recovery across 12 PLA15 crystals (10 of 12 beat random). Panel b reports free-ligand water placement F1 across 32 EV-A71 2A crystals (mean 0.52, gain over random 0.47) and Hsp90 3RLP (mean 0.17, gain 0.10). Panels c and d show ray-traced 3D pocket overlays (crystal waters red; GCMC sites blue) with 2D ligands. Panel e plots UMA interaction energies against 100 K thermal order on persistent EV-A71 sites HS004 and HS009 (Spearman rho = -0.55).

![Fig. 4](results/figs/F4_benchmark_holo_water_f1_3d_and_nnp.png)
<!-- caption sidecar: results/figs/F4_benchmark_holo_water_f1_3d_and_nnp.commentary.md -->

**Fig. 5 | Published Water-Set free-energy rescue, EV-A71 2A replicate forensics, post-data filter refutation, and top EV-A71 ligands.** Panel a compares dry OpenFE against water-aware perturbations on per-target edge MAE across 8 targets (7 of 8 improve on ligand RMSE). Panel b plots EV-A71 three-replicate free-energy range against minimum adjacent coupling overlap across 51 edges (Spearman rho = -0.39). Panel c compares random-null beat shares for outlier removal (0.21; registered after the data existed) and spread weights (0.56; registered after the data existed) against 9 of 9 seeded edge recovery. Panel d shows 2D structures and experimental free energies for the top 10 EV-A71 2A crystal ligands.

![Fig. 5](results/figs/F5_rbfe_waterset_ev71_forensics_and_top10_2d.png)
<!-- caption sidecar: results/figs/F5_rbfe_waterset_ev71_forensics_and_top10_2d.commentary.md -->

**Fig. 6 | Hsp90 3RLP transformation network, sequential water-triad displacement, 22-window OpenFE parity, and W903 clash forensics.** Panel a maps the 13-edge Hsp90 3RLP transformation network with 2D structures for all 11 ligands C7 through C17. Panel b traces stationary GCMC occupancies across W902, W901, W903, and HOH A6 across sequential displacement regimes. Panel c compares initial versus final 6.0 ns buried triad water counts across three hydration modes (Spearman rho = 0.89). Panel d verifies 22-window OpenFE soft-core thermodynamic integration against MBAR (Pearson r = 0.99) and C13-to-C17 trapped-W903 bias (6.76 kcal/mol). Panels e to h show locked-camera 3D pockets across sequential regimes and the 1.33 Å W903 clash with C17.

![Fig. 6](results/figs/F6_hsp90_network_4regime_3d_clash_and_22win.png)
<!-- caption sidecar: results/figs/F6_hsp90_network_4regime_3d_clash_and_22win.commentary.md -->

**Fig. 7 | Deposited CRY1 and CRY2 3D pocket water networks, active-wall sealing, PME acceptance, and crystal water recovery F1.** Panels a and b overlay 3D pockets of deposited CRY1 7DLI (KL001) and CRY2 7V8Z (SHP656). Electric-blue spheres mark conserved anchors WA1, WA2, and WC beside red labile waters and labeled side chains. Panel c contrasts per-isoform open-sphere low-potential perimeter leakage (2.80 CRY1; 1.58 CRY2) against sealed 44-window isotherms (1.00; 1.00). Panel d compares 5 coupled GPU PME acceptance modes on holo CRY2 7V8Z (0.0067% uniform to 0.152% screened and 0.230% full-water SPO). Panel e shows per-crystal water recovery F1 across 8 CRY1 (0.40; registered after the data existed) and 5 CRY2 (0.39; registered after the data existed) PDBs versus permuted controls.

![Fig. 7](results/figs/F7_cry1_cry2_pdb18_pockets_wall_pme_and_f1.png)
<!-- caption sidecar: results/figs/F7_cry1_cry2_pdb18_pockets_wall_pme_and_f1.commentary.md -->

**Fig. 8 | Site-resolved cryptochrome GCI stability, 3D SHP656 versus TH301 crowding, LORO residue coupling, and Trp399 side-chain switch.** Panel a reports 44-window coupled GCI hydration free energies across WA1, WA2, WC, and WE in CRY1 and CRY2. Inner CRY1 anchors bind more favorably than entrance site WE (-11.33 kcal/mol). Panel b overlays CRY2 modulators SHP656 (7V8Z) and TH301 (7EJ9) beside WA1, WA2, WC, and entrance WE near Trp417. Panel c matches 26-residue MACE-POLAR-1M LORO interaction energies across homologous CRY1 and CRY2 pocket side chains. Panels d and e show CRY1 Trp399 side-chain rotation exceeding helical backbone spread (57.10 deg) with its 10-crystal 3D overlay.

![Fig. 8](results/figs/F8_cry_site_gci_loro_and_trp399_switch.png)
<!-- caption sidecar: results/figs/F8_cry_site_gci_loro_and_trp399_switch.commentary.md -->

**Fig. 9 | Crystal modulator labile-water displacement, orthogonal ITbM mechanism separation, crystal similarity, and top mechanism leaders.** Panel a shows all 16 solvated CRY1 holo-onto-apo pairs preserve WA1 and WA2 while displacing 2 to 7 labile waters (mean 4.56). All 5 holo CRY2 alignments onto apo 7D0N likewise displace 2 entrance waters (apo CRY2 4I6E and 7D0N lack modeled inner WA1/WA2). Panel b plots ProLIF Tanimoto against unrelaxed 5.0 Å cutout gain separating neural-potential poses from 0.00 to 0.60 kcal/mol water-count fallbacks. Panel c validates selected leads on ProLIF IFP (0.38 CRY1; 0.40 CRY2) and 3D shape over 100 Å shifted controls. Panel d depicts 2D structures for KL001, SHP656, and top single-isoform leaders ITBM-05169, ITBM-07761, ITBM-31109, ITBM-12687, ITBM-06939, and ITBM-33046.

![Fig. 9](results/figs/F9_itbm_displacement_orthogonality_and_leaders_2d.png)
<!-- caption sidecar: results/figs/F9_itbm_displacement_orthogonality_and_leaders_2d.commentary.md -->

**Fig. 10 | Co-aligned 3D lead poses, polarizable quantum dual-lead cutout audit, and complete 10-compound dual minimax gallery.** Panels a and b overlay docked starting poses of ITBM-14823 in CRY1 7DLI and ITBM-00155 in CRY2 7V8Z. Panels c and d report unrelaxed 5.0 Å MACE-POLAR-1M and UMA wet cutout energies separately for CRY1 7DLI and CRY2 7V8Z. Polarizable evaluation exposes rigid cross-crystal clashes for ITBM-13188 (+2545.35 kcal/mol) and ITBM-18453 (+762.76 kcal/mol) in 7V8Z and fallback-masked ITBM-15966 (+1221.57 kcal/mol) in 7DLI. Conversely, ITBM-13188 (-42.92 kcal/mol) and ITBM-18453 (-44.43 kcal/mol) fit rigid 7DLI, whereas ITBM-15966 (-51.77 kcal/mol) fits rigid 7V8Z near SHP656 (-57.77 kcal/mol). Panel e displays 2D chemical structures and isoform scores for all 10 dual-isoform minimax Pareto shortlist compounds.

![Fig. 10](results/figs/F10_dual_leads_3d_qm_cutout_audit_and_2d_gallery.png)
<!-- caption sidecar: results/figs/F10_dual_leads_3d_qm_cutout_audit_and_2d_gallery.commentary.md -->

**Fig. 11 | Explicit-water CRY1 and CRY2 trajectories, empty-sphere anchor refilling, and all 10 unrestrained paired-trajectory ITbM leads.** Panels a and b plot raw ligand heavy-atom RMSD (3.09 Å CRY1; 1.87 Å CRY2) against ProLIF contact retention across 58 trajectories. Panel c reports blind empty-sphere WA1 and WA2 refilling across primary (0.84; 0.62) and combined (0.87; 0.73) cohorts beside paired ProLIF deltas (0.07; 0.05). Panel d displays 2D chemical structures, anchor occupancies, and RMSDs for all 10 unrestrained paired-trajectory ITbM leads.

![Fig. 11](results/figs/F11_explicit_md_trajectories_refill_and_leads_2d.png)
<!-- caption sidecar: results/figs/F11_explicit_md_trajectories_refill_and_leads_2d.commentary.md -->

**Fig. 12 | Steric packing ceiling, CRY1 BEDROC20 size-confound disclosure, CRY2 AUROC, and all 8 holo CRY1 crystal modulators.** Panel a compares 0.85-capped prospective ITbM leads against larger native co-crystal activators across 8 CRY1 and 5 CRY2 PDBs. Panel b reports CRY1 BEDROC20 for positive heavy atoms (0.94; registered after the data existed), dry GNINA (0.62), cutout gain (0.11), and shuffled null (0.11). Panel c compares 5-PDB CRY2 holo AUROC between unrelaxed cutout scoring (0.58) and dry GNINA CNN docking (0.89). Panel d depicts 2D chemical structures, heavy-atom counts, and packing fractions for all 8 deposited holo CRY1 crystal modulators.

![Fig. 12](results/figs/F12_packing_bedroc20_cry2_auroc_and_modulators_2d.png)
<!-- caption sidecar: results/figs/F12_packing_bedroc20_cry2_auroc_and_modulators_2d.commentary.md -->

## Tables

**Table 1 | Conceptual comparison of structure-based hydration and ligand scoring paradigms versus this open-source workflow.** Contrasts solvent thermodynamics, polarizable cooperativity, boundary confinement, and software accessibility across 6 frameworks.

| Method paradigm | Representative tools | Buried exchange kinetics | Polarizable three-body | Open-groove confinement | License model |
|---|---|---|---|---|---|
| Dry receptor docking | GNINA, AutoDock | Absent | Absent | Not applicable | Open-source |
| Static grid solvation | GIST, 3D-RISM | Fixed rigid solute | Absent | Bulk reference box | Academic or open |
| Fixed-water RBFE | Standard OpenFE | Kinetically trapped | Fixed-charge only | Not applicable | Open-source |
| Proprietary GCMC FEP | WaterMap, FEP+ | Pre-equilibrated | Commercial terms | Empirical cap | Commercial |
| Uniform GCMC titration | Standard Loch, grand | Low holo acceptance | Absent without NNP | Unconfined bulk leaks | Open-source |
| Present workflow | Screened SPO, active GCI, MACE | Coupled REX and 6D SPO | Full LOWO and LORO | Soft active wall at 4.29 Å | Open-source |

**Table 2 | Act two benchmark water recovery F1, polarizable interaction parity, and thermal B-factor correlations across holo PLA15, Hsp90, EV-A71 2A, and 14-receptor cohorts.** Lists resampling units, estimates, and physical conclusions.

| Benchmark observable | Cohort | Metric and estimate | Physical conclusion |
|---|---|---|---|
| Holo PLA15 SPO-GCMC vs random F1 | 12 receptors | 10 of 12 (p = 0.0386) | Exceeds accessible-volume random draws |
| Holo PLA15 SPO-GCMC minus MD F1 | 12 receptors | 0.03 [-0.07, +0.11] (p = 0.557) | Comparable to pre-solvated plain MD |
| Hsp90 3RLP GCMC minus random F1 | 8 ligands | 0.10 | GCMC mean 0.17 beats random |
| EV-A71 2A GCMC minus random F1 | 32 ligands | 0.47 | GCMC mean 0.52 (max 0.73) |
| 14-receptor free-ligand GCMC F1 | 14 receptors | 11 of 14 | Outperforms uniform controls globally |
| Buried vs exposed site F1 | 14 receptors | 0.38 (R² = 0.14), p = 0.0035 | Deep pocket hydration tracks burial |
| EV-A71 persistent UMA vs thermal order | 32 ligands | -0.55 (R² = 0.30), p = 0.0005 | Energetics track crystal thermal stability |
| Hsp90 MACE-POLAR-1M vs UMA wet parity | 11 ligands | 0.98 (R² = 0.96), p = 0.0005 | Explicit hydrated energy parity |
| Hsp90 fixed-charge MM/OBC2 vs exp | 11 ligands | 0.76 (R² = 0.58), p = 0.006 | Outperforms single-frame NNP/OBC2 |
| Hsp90 consensus MACE+UMA/OBC2 vs exp | 11 ligands | 0.49 (R² = 0.24), p = 0.14 | Inconclusive single-frame trend |
| PLA15 MACE-OFF23 vs OrbMol-v2 parity | 15 systems | 0.95 (R² = 0.90), p = 0.0005 | Strong cross-potential agreement |
| Cryogenic single-crystal B-factors | 14 receptors (77 rows) | 0.09 (R² = 0.0083), p = 0.666 | Inconclusive global rank across crystals |

**Table 3 | Act one sampling validation and Act two multi-target RBFE rescue, EV-A71 forensics, and Hsp90 22-window OpenFE completion.** Includes post-data filter disclosures (registered after the data existed).

| System and protocol test | Cohort | Baseline / dry | Hydrated / SPO-GCMC | Quantitative outcome |
|---|---|---|---|---|
| Coupled REX vs single-walker GCI | 35 pairs | 9 of 9 sweeps inverted | Coupled Adams exchange | 35 of 35 monotone pairs; shift 0.55 kcal/mol |
| TAF1(2) vs Hsp90 active boundary | 8 seeds | Unconfined permeable | Soft wall at 4.29 Å | TAF1(2) -31.32 kcal/mol; Hsp90 C9 -0.09 kcal/mol |
| Multi-engine bulk TIP3P density | 8 seeds per engine | Standard 0.986 g/mL | Loch 12.0 Å, grand 10.0 Å, Loch 7.5 Å | 0.99 g/mL, 0.98 g/mL, 0.98 g/mL (72 of 72 tasks) |
| Continuum 6D & EV-A71 HS001 hysteresis | 8 seeds | Uniform -5.75 kcal/mol; 70.4 ns uniform -3.36 kcal/mol [-3.85, -2.87] | 44 x 240 (52.8 ns) SPO -0.78 kcal/mol | SPO beats 70.4 ns uniform by 2.58 kcal/mol [+1.97, +3.05] (p = 0.00781; 10.61x acc.) |
| Water-Set target ligand RMSE | 8 targets | Dry OpenFE | Water-aware protocol | 7 of 8 improve (p = 0.0703) |
| BRD4 & CHK1 forensic split | 23 edges | BRD4 0.65 kcal/mol | BRD4 0.98 kcal/mol | Stripped CHK1 edge 3.75 kcal/mol to 0.82 kcal/mol |
| EV-A71 post-data filters vs seeded fix | 9 edges | Filter 0.21; weights 0.56 | Distinct GCMC seeds (12.24 sites) | Nulls refute filters; 9 of 9 edges recovered |
| Hsp90 dewetting & 22-win TI/MBAR | 13 tasks | Dewet MAE 1.68 kcal/mol | Dewet MAE 0.72 kcal/mol; 13 of 13 ovlp | TI vs MBAR 0.99; W903 trap 6.76 kcal/mol [+6.11, +7.46] (p = 0.0312) |

**Table 4 | Act three strict 18-PDB CRY1 and CRY2 cohort curation, PME acceptance, water F1, polarizable LOWO/three-body, GCI, and Trp399 switch.** Summarizes deposited structures only.

| Cryptochrome observable | Cohort | CRY1 (10 PDBs) | CRY2 (8 PDBs) | Physical finding |
|---|---|---|---|---|
| RCSB PDB admission vs non-PDB | 18 structures | 10 admitted | 8 admitted | 6 unpublished quarantined; 0 of 8 non-PDB test fixtures admitted |
| Cavity vs GCMC water count | 8 structures / 5 structures | 0.38 (R² = 0.15) [-0.38, +1.00] (p = 0.378) | -0.80 (R² = 0.64) [-1.00, -0.11] (p = 0.124) | Inconclusive CRY1; unresolved negative trend in CRY2 |
| Blind refill F1 & 7V8Z PME acceptance | 496 candidate hydration sites / 501 candidate hydration sites (8 seeds PME) | Blind F1 0.20 | Blind F1 0.18; 7V8Z 0.152% vs 0.0067% | 7V8Z PME gain 0.14 % (p = 0.00781) |
| Holo crystal water F1 (registered after the data existed) | 8 structures / 5 structures | 0.40 (diff 0.06) | 0.39 (diff 0.09) | 7V8Z cluster occ AUROC (112 clusters): 0.91 |
| Polarizable LOWO & three-body | 40 pocket water sites / 28 pocket water sites | 0.98 (R² = 0.96); mag 0.36 kcal/mol | 0.99 (R² = 0.98); mag 0.46 kcal/mol | Signed bridging open (-0.14 kcal/mol; -0.19 kcal/mol) |
| 44-window inner vs entrance | 24 titration curves / 48 titration curves | Monotonic 1.00 | Monotonic 1.00 | CRY1 inner beats WE (-11.33 kcal/mol [-12.62, -9.95], p = 0.0001) |
| Apo 4I6E vs 6KX4 (1 pair) | 18 inner-site pairs | Inner ref 6KX4 | Inner -1.66, 7.90 kcal/mol | Entrance WE +1.40, -8.67 kcal/mol |
| Trp399/Trp417 helix & LORO | 10 structures / 8 structures | Helix 10 of 10; phi SD 4.65 deg | Helix 8 of 8; LORO 0.95 (R² = 0.90) | CRY1 side-chain 57.10 deg; CRY1 LORO 0.99 (R² = 0.98) |
| Holo-onto-apo water shift | 16 CRY1 / 10 CRY2 pairs | 16 of 16 WA kept; mean 4.56 labile | 5 7D0N pairs displace 2 WE | All 26 of 26 WA clear (labile-minus-WA gap 3.19); apo CRY2 lack inner WA |

**Table 5 | Prospective ITbM nominations fully listed, polarizable quantum dual-lead audit, 58 explicit PDB trajectories, and CRY1 BEDROC disclosure.** Lists nominated compounds across every cohort.

| Cohort or test | Full compound IDs or cohort count | Direct physical readout | Similarity / QM cutout / MD / BEDROC |
|---|---|---|---|
| CRY1 network top 10 (7DLI) | ITBM-05169, ITBM-32191, ITBM-26136, ITBM-05954, ITBM-33220, ITBM-15725, ITBM-10512, ITBM-07686, ITBM-15608, ITBM-31979 | Top gain +43.15 kcal/mol; rank two +24.10 kcal/mol | Two-tier cutout/fb vs IFP (-0.0085, p = 0.76) |
| CRY2 network top 10 (7V8Z/7EJ9) | ITBM-12687, ITBM-33046, ITBM-09837, ITBM-13555, ITBM-18695, ITBM-33749, ITBM-11435, ITBM-15704, ITBM-05954, ITBM-12398 | Top gain +35.16 kcal/mol; rank two +17.22 kcal/mol | Two-tier cutout/fb vs IFP (-0.02, p = 0.424) |
| CRY1 & CRY2 IFP / labile leaders | ITBM-07761, ITBM-31109 (CRY1); ITBM-06939, ITBM-12687, ITBM-32987 (CRY2) | IFP 0.67 / 0.65; 8 CRY1 labile | CRY2 labile #1 ITBM-12687, non-net ITBM-32987; IFP 0.38 / 0.40 (Table S4) |
| Dual minimax Pareto 10 & QM cutouts | ITBM-13188, ITBM-12395, ITBM-04960, ITBM-12844, ITBM-31978, ITBM-31624, ITBM-13296, ITBM-14082, ITBM-15966, ITBM-18453 | 7DLI: ITBM-13188 -42.92 kcal/mol, ITBM-18453 -44.43 kcal/mol, ITBM-15966 +1221.57 kcal/mol | 7V8Z: ITBM-15966 -51.77 kcal/mol (SHP656 -57.77 kcal/mol); ITBM-13188 +2545.35 kcal/mol, ITBM-18453 +762.76 kcal/mol |
| Unrestrained 27.5 ns / 25.0 ns dual-lead MD | ITBM-13188, ITBM-15966, ITBM-18453 (14 of 14 verified tasks) | Combined refill: CRY1 0.87 [0.78, 0.93] (p = 0.00391); CRY2 0.73 [0.57, 0.89] (p = 0.00391) | RMSD (SPO / MD): ITBM-18453 2.45 Å / 1.70 Å CRY1, 2.70 Å / 1.91 Å CRY2; ITBM-13188 2.75 Å / 1.85 Å CRY1, 9.60 Å / 5.10 Å CRY2; ITBM-15966 2.49 Å / 2.71 Å CRY2, 5.89 Å / 4.80 Å CRY1 |
| Paired 5.0 ns & 27.5 ns MD leads | CRY1: ITBM-12463, ITBM-12774, ITBM-07686, ITBM-26136, ITBM-15608; CRY2: ITBM-15704, ITBM-32987, ITBM-09932, ITBM-13863, ITBM-11435; 27.5 ns: ITBM-14823, ITBM-00155, ITBM-14400 | Raw RMSD 3.09 Å CRY1 / 1.87 Å CRY2; refill 0.84 / 0.62 | ProLIF retention delta 0.07 [-0.039, +0.183] / 0.05 [-0.064, +0.148] |
| CRY1 BEDROC (alpha 20, registered after the data existed) & CRY2 AUROC | 8 CRY1 PDBs (29.25 vs 19.50 atoms); 5 CRY2 PDBs | Pos-heavy 0.94; dry 0.62; cutout 0.11 | Dry-pos -0.32; CRY2 AUROC 0.89 dry vs 0.58 |

## Supplementary Information

Fig. S1 to Fig. S9 and Table S1 to Table S6 document complete statistical verification and full molecule listings across all three acts. Fig. S1 verifies Act one and Act three thermodynamic integration versus 1D MBAR parity, B1/B2 cadence reproducibility, per-seed PME acceptance, and 64-trial Rosenbluth normalization. Fig. S2 and Fig. S3 document Act two 14-receptor water placement, 15-system PLA15 parity, and MACE-POLAR-1M versus UMA cross-potential parity. Fig. S4 and Fig. S5 report 8-target Water-Set RMSE, CHK1 versus BRD4 forensics, EV-A71 replicate divergence, and Hsp90 22-window overlap checks. Fig. S6 and Fig. S7 present Act three 18-PDB cavity volumes alongside Trp399 and Trp417 rotamers. Fig. S8 and Fig. S9 display the 25-compound ITbM 2D gallery, per-crystal CRY1 BEDROC20, CRY2 AUROC, and all 5 holo CRY2 modulators.

**Fig. S1 | Grand-canonical thermodynamic integration versus 1D MBAR parity, 44-window B1/B2 cadence reproducibility, per-seed PME acceptance, and Rosenbluth density parity.** Panel a checks thermodynamic integration versus 1D MBAR parity across 72 cryptochrome titrations. Panel b compares independent B1 and B2 window cadences in CRY1 6KX4 and CRY2 4I6E and 7EJ9. Panels c and d verify seed-by-seed PME acceptance and 64-trial Rosenbluth normalization parity (-0.0028).

![Fig. S1](results/figs/SF1_gci_mbar_cadence_and_spo_rosenbluth.png)
<!-- caption sidecar: results/figs/SF1_gci_mbar_cadence_and_spo_rosenbluth.commentary.md -->

**Fig. S2 | 14-complex crystallographic F1 benchmark, 2VOT/2CET/10GS 3D overlays, PLA15 neural-potential parity, and cryogenic B-factor contrast.** Panel a compares GCMC water recovery against random placement across 14 crystal benchmark receptors (11 of 14). Panels b to d pair 3D overlays and perceived 2D ligands for 2VOT, 2CET, and 10GS. Panel e plots 15-system PLA15 parity comparing MACE-OFF23 medium against QM (Spearman rho = 0.84), OrbMol-v2 (Spearman rho = 0.95), and UMA (Spearman rho = 0.84). Panel f contrasts normalized thermal order against GCMC occupancy across the 14-receptor set (Spearman rho = 0.09).

![Fig. S2](results/figs/SF2_pla15_benchmark_f1_3d_mace_bfactor.png)
<!-- caption sidecar: results/figs/SF2_pla15_benchmark_f1_3d_mace_bfactor.commentary.md -->

**Fig. S3 | MACE-POLAR-1M versus UMA cross-potential parity on CRY1/CRY2 PDB LOWO sites and Hsp90 hydrated complexes.** Panel a plots MACE-POLAR-1M versus UMA leave-one-water-out parity across deposited CRY1 (Spearman rho = 0.98) and CRY2 (Spearman rho = 0.99) pocket waters. Panel b plots MACE-POLAR-1M versus UMA hydrated cutout interaction-energy parity across 11 Hsp90 3RLP complexes (Spearman rho = 0.98). Panel c compares Hsp90 experimental affinity correlations for MM/OBC2 (Spearman rho = 0.76), consensus NNP/OBC2 (Spearman rho = 0.49), UMA-OBC2 (Pearson r = 0.61), and null (0.230).

![Fig. S3](results/figs/SF3_mace_vs_uma_cross_potential_parity.png)
<!-- caption sidecar: results/figs/SF3_mace_vs_uma_cross_potential_parity.commentary.md -->

**Fig. S4 | Published 8-target Water-Set ligand RMSE, per-edge CHK1 versus BRD4 error forensics, and EV-A71 replicate divergence.** Panel a compares dry OpenFE against water-aware ligand RMSE across 8 published targets (7 of 8 improved, BRD4 0.65 kcal/mol to 0.98 kcal/mol). Panel b ranks individual BRD4 and CHK1 perturbation edges showing stripped CHK1 rescue (3.75 kcal/mol to 0.82 kcal/mol; 0.36 kcal/mol). Panel c shows fixed-water replicate divergence across 32 EV-A71 2A ligands comparing replicate one (linear Pearson R-squared 0.47) against replicates two (0.01) and three (0.03).

![Fig. S4](results/figs/SF4_waterset_8target_and_chk1_brd4_edges.png)
<!-- caption sidecar: results/figs/SF4_waterset_8target_and_chk1_brd4_edges.commentary.md -->

**Fig. S5 | Hsp90 3RLP per-edge errors, dewetting free-energy correlation parity, and 22-window OpenFE overlap verification.** Panel a ranks all 13 Hsp90 3RLP perturbation edges comparing unseeded dry against GCMC-seeded absolute errors. Panel b compares predicted against experimental perturbation free energies across dewetting transitions (Pearson r = 0.91) and all 13 edges (Pearson r = 0.64 vs dry 0.46). Panel c verifies that all 13 of 13 22-window OpenFE tasks clear the 0.03 adjacent coupling overlap floor (mean 0.07).

![Fig. S5](results/figs/SF5_hsp90_edges_ddg_parity_and_22win.png)
<!-- caption sidecar: results/figs/SF5_hsp90_edges_ddg_parity_and_22win.commentary.md -->

**Fig. S6 | Complete 18-PDB CRY1 and CRY2 pocket cavity volumes, inner crystal waters, and GCMC water counts.** Panel a orders pocket cavity volumes across all 10 CRY1 and 8 CRY2 deposited PDB structures. It separates cofactor cleft 4I6G (758.6 Å³) from non-cofactor means (413.7 Å³ vs 374.4 Å³). Panel b stacks 300 K GCMC water counts (21.9 to 28.7) above 100 K inner-pocket crystal waters across holo CRY1 and CRY2 structures. Panel c plots GCMC water counts against cavity volume in CRY1 (Spearman rho = 0.38) and CRY2 (Spearman rho = -0.80).

![Fig. S6](results/figs/SF6_pdb18_volumes_and_water_counts.png)
<!-- caption sidecar: results/figs/SF6_pdb18_volumes_and_water_counts.commentary.md -->

**Fig. S7 | CRY1 Trp399 and CRY2 Trp417 helical backbone dihedrals, side-chain rotamers, and consensus water B-factors.** Panel a plots backbone phi and psi dihedrals across all 10 CRY1 (10 of 10 alpha-helical) and 8 CRY2 (8 of 8 alpha-helical) deposited crystals. Panel b plots side-chain chi1 and chi2 rotamers separating three periodic CRY1 Trp399 basins. Panel c plots cross-crystal consensus water site occupancy against normalized B-factor across conserved and labile CRY1 and CRY2 sites.

![Fig. S7](results/figs/SF7_trp399_trp417_rotamers_and_dihedrals.png)
<!-- caption sidecar: results/figs/SF7_trp399_trp417_rotamers_and_dihedrals.commentary.md -->

**Fig. S8 | Complete 25-compound 2D gallery of top-10 CRY1 network, top-10 CRY2 network, and 27.5 ns MD ITbM leads.** Chemical structures for the top 10 CRY1 7DLI (ITBM-05169 to ITBM-31979) and top 10 CRY2 (ITBM-12687 to ITBM-12398) network-ranked Nagoya ITbM nominations. The bottom row depicts all 3 C-alpha-restrained 27.5 ns trajectory compounds (ITBM-14823, ITBM-00155, ITBM-14400) alongside top CRY1 IFP and labile leaders (ITBM-07761, ITBM-31109). Card labels distinguish polarizable 5.0 Å cutout scores from discrete 0.00 to 0.60 kcal/mol water-count fallbacks alongside ProLIF IFP Tanimoto values.

![Fig. S8](results/figs/SF8_all_nominated_itbm_leads_2d_gallery.png)
<!-- caption sidecar: results/figs/SF8_all_nominated_itbm_leads_2d_gallery.commentary.md -->

**Fig. S9 | Per-crystal 8-PDB CRY1 BEDROC20, 5-PDB CRY2 AUROC, and all 5 deposited holo CRY2 crystal modulators.** Panel a compares within-crystal BEDROC20 across 8 holo CRY1 PDBs for positive heavy atoms (0.94; registered after the data existed), dry GNINA (0.62), and cutout gain (0.11). Panel b reports 5-PDB CRY2 holo AUROC (0.58 cutout vs 0.89 dry GNINA). Panel c depicts 2D chemical structures, heavy-atom counts, and packing fractions for all 5 deposited holo CRY2 crystal modulators (4MLP, 6KX8, 7EJ9, 7V8Y, and 7V8Z).

![Fig. S9](results/figs/SF9_per_crystal_cry1_bedroc20_and_cry2_auroc.png)
<!-- caption sidecar: results/figs/SF9_per_crystal_cry1_bedroc20_and_cry2_auroc.commentary.md -->

**Table S1 | Act one statistical verification ledger for coupled replica exchange, dual estimators, active boundaries, continuum 6D SPO-GCMC, and EV-A71 HS001 hysteresis closure.** Reports resampling units and adjudicated outcomes.

| Claim description | N | Outcome |
|---|---|---|
| Water-Set targets passing automated staging validation | 8 targets | 8 of 8 |
| Crystal-retained mode preserves deposited water count | 8 targets | 8 of 8 |
| Unseeded dry mode retains zero receptor waters | 8 targets | 0 molecules |
| Deterministic collision-free RNG seed derivation | 8 targets | 8 of 8 |
| Coupled Adams replica exchange monotonic pair fraction | 35 pairs | 35 of 35 |
| Archived single-walker sweeps failing strict monotonicity | 9 sweeps | 9 of 9 |
| Isotonic minus raw integration shift on inverted sweeps | 9 sweeps | 0.55 kcal/mol |
| Analytical isotherms exact free-energy recovery | 8 curves | 8 of 8 |
| Analytical partition GC-TI recovery check | 8 converged replica-exchange seeds | 8 of 8 |
| 1D MBAR vs GC-TI analytical dual-estimator parity | 8 converged replica-exchange seeds | 8 of 8 |
| Hsp90 network GC-TI vs 1D MBAR dual-estimator difference | 8 seeds | 0.05 kcal/mol |
| Fast ramp nonequilibrium window gap | 36 windows | 1.11 waters |
| Slower equilibration reduces nonequilibrium window gap | 36 windows | 0.42 waters |
| Permeable vs restrained task integrity verification | 96 tasks | 96 of 96 |
| OpenMM active-wall zero GCMC bias check | 8 OpenMM wall seeds | 8 of 8 |
| Bulk unrestrained low-potential leak check | 8 seeds | 8 of 8 |
| Permeable minus restrained low-potential occupancy | 8 seeds | 2.11 waters |
| Bulk TIP3P permeable equilibrium liquid density | 8 seeds | 8 of 8 |
| Multi-engine bulk TIP3P receipt & GPU-hour reconciliation | 72 simulation tasks | Receipts 72 of 72; GPU-hours 72 of 72 |
| Bulk TIP3P Loch (12.0 Å switch) equilibrium density | 8 seeds | 0.99 g/mL [0.986, 0.992] (null -0.0012 g/mL) |
| Bulk TIP3P grand (10.0 Å dispersion) equilibrium density | 8 seeds | 0.98 g/mL [0.976, 0.983] (null -0.0016 g/mL) |
| Bulk TIP3P Loch (7.5 Å cutoff) equilibrium density | 8 seeds | 0.98 g/mL [0.979, 0.982] (null -0.00013 g/mL) |
| Fixed-volume NVT overfilled-minus-empty density offsets | 8 seeds per engine | Loch 12.0 Å 0.07 g/mL; grand 10.0 Å 0.07 g/mL; Loch 7.5 Å 0.07 g/mL |
| Fixed-volume NVT shifted (-5.50 kcal/mol) density increments | 8 seeds per engine | Loch 12.0 Å 0.02 g/mL (p = 0.00781); grand 10.0 Å 0.02 g/mL (p = 0.00781); Loch 7.5 Å 0.02 g/mL (p = 0.00781) |
| Bulk TIP3P restrained vs permeable caging excess | 8 seeds | 42.69 kcal/mol |
| Enclosed Hsp90 C9 permeable minus restrained shift | 8 seeds | -0.09 kcal/mol |
| Enclosed Hsp90 C7 minus C9 network free energy | 8 seeds | -11.68 kcal/mol |
| Enclosed Thrombin 2ZFF zero low-potential leak | 8 seeds | 8 of 8 |
| Enclosed Thrombin 2ZFF permeable minus restrained shift | 8 seeds | -2.29 kcal/mol |
| Enclosed Thrombin 2ZFF bidirectional hysteresis | 8 seeds | -0.29 kcal/mol |
| Open-groove TAF1(2) 5I1Q permeable bulk leak | 8 seeds | -31.32 kcal/mol |
| Screened voxel mathematical and detailed-balance checks | 12 checks | 12 of 12 |
| Cavity-dipole normalization and balance checks | 10 checks | 10 of 10 |
| Literature orientational-bias formula transcriptions | 12 comparisons | 12 of 12 |
| Continuum SPO density vs 64-trial Rosenbluth parity | 16 states | -0.0028 |
| Continuum 6D screened vs uniform acceptance gain | 16 states | 1.15 % |
| Continuum 3D cavity vs uniform acceptance standard | 16 states | 0.84 % |
| Continuum screened stationary occupancy residual | 16 states | 0.21 waters |
| EV-A71 HS001 36 x 80 uniform wet-minus-dry hysteresis | 8 seeds | -5.75 kcal/mol |
| EV-A71 HS001 36 x 80 SPO wet-minus-dry hysteresis | 8 seeds | -1.47 kcal/mol |
| EV-A71 HS001 36 x 80 SPO absolute hysteresis reduction | 8 seeds | -4.28 kcal/mol |
| EV-A71 HS001 36 x 80 SPO acceptance speedup | 8 seeds | 9.62 |
| EV-A71 HS001 44 x 240 SPO hysteresis closure ([-1.24, -0.37]) | 8 seeds | -0.78 kcal/mol |
| EV-A71 HS001 44 x 240 paired absolute hysteresis reduction | 8 seeds | -4.97 kcal/mol |
| EV-A71 HS001 44 x 240 acceptance speedup ratio | 8 seeds | 6.23 |
| EV-A71 HS001 GC-TI vs MBAR hysteresis difference | 8 seeds | 0.02 kcal/mol |
| EV-A71 HS001 extended 44 x 320 (70.4 ns) uniform task verification | 16 simulation tasks | Receipts 16 of 16; GPU-h 16 of 16; ovlp 16 of 16; thermo 16 of 16 (null -0.08 h) |
| EV-A71 HS001 extended 70.4 ns uniform open hysteresis ([-3.85, -2.87]) | 8 seeds | -3.36 kcal/mol; shift vs short uniform -2.39 kcal/mol (p = 0.00781) |
| EV-A71 HS001 52.8 ns SPO advantage over 70.4 ns uniform ([+1.97, +3.05]) | 8 seeds | 2.58 kcal/mol (p = 0.00781); 10.61-fold acceptance (null -0.11 kcal/mol) |
| EV-A71 HS001 extended 70.4 ns uniform GC-TI, BAR, & MBAR parity | 8 seeds | GC-TI diff -0.12 kcal/mol; BAR diff -0.11 kcal/mol; SE bound 8 of 8 |

**Table S2 | Act two statistical verification ledger for holo PLA15 water recovery, polarizable NNP benchmarks, Water-Set RBFE, EV-A71 forensics (registered after the data existed), and Hsp90 22-window completion.** Lists resampling units and outcomes.

| Claim description | N | Outcome |
|---|---|---|
| Holo PLA15 run integrity and move floor | 90 tasks | 90 of 90 |
| Holo PLA15 SPO-GCMC beats accessible random F1 | 12 receptors | 10 of 12 |
| Holo PLA15 polar-contact standard beats random F1 | 10 receptors | 9 of 10 |
| Holo PLA15 SPO-GCMC minus plain MD F1 (1.4 Å) | 12 receptors | 0.03 |
| Holo PLA15 SPO-GCMC minus plain MD F1 (tighter cutoff) | 12 receptors | 0.03 |
| Holo PLA15 MD seed empirical null | 12 receptors | -0.0042 |
| Holo PLA15 canonical sign-flip null control | 12 receptors | -0.06 |
| Hsp90 3RLP GCMC beats random F1 | 8 ligands | 0.10 |
| EV-A71 2A GCMC beats random F1 | 32 ligands | 0.47 |
| EV-A71 persistent UMA vs thermal order | 32 ligands | -0.55 (R² = 0.30) |
| 14-receptor free-ligand GCMC beats random F1 | 14 receptors | 11 of 14 |
| 14-receptor frozen-ligand GCMC beats random F1 | 7 receptors | 6 of 7 |
| 14-receptor free-ligand mean F1 ceiling | 14 receptors | 0.24 |
| 14-receptor buried vs exposed recovery | 14 receptors | 0.38 (R² = 0.14) |
| PLA15 MACE-OFF23 medium vs QM (zero-null test) | 15 systems | 0.84 (R² = 0.71) |
| PLA15 MACE-OFF23 truncation parity | 15 systems | 0.99 (R² = 0.98) |
| PLA15 MACE-OFF23 vs OrbMol-v2 parity | 15 systems | 0.95 (R² = 0.90) |
| PLA15 MACE-OFF23 vs UMA parity | 15 systems | 0.84 (R² = 0.71) |
| Hsp90 MACE-POLAR-1M vs UMA wet parity | 11 ligands | 0.98 (R² = 0.96) |
| Hsp90 MACE-POLAR-1M vs UMA triad three-body parity | 11 ligands | 0.94 (R² = 0.88) |
| Hsp90 fixed-charge MM/OBC2 vs exp dG | 11 ligands | 0.76 (R² = 0.58) |
| Hsp90 consensus MACE+UMA/OBC2 vs exp dG | 11 ligands | 0.49 (R² = 0.24) |
| Hsp90 hydrated UMA-OBC2 vs exp dG (null 0.230) | 11 ligands | 0.61 (R² = 0.37) |
| Water-Set 8-target ligand RMSE rescue (p = 0.0703) | 8 targets | 7 of 8 |
| Water-Set heavy-atom change standard | 8 targets | -0.09 (R² = 0.009) |
| CHK1/BRD4 intact vs labile forensics | 23 edges | 0.36 kcal/mol |
| EV-A71 identical starting coordinates across replicates | 51 edges | 51 of 51 |
| EV-A71 median three-replicate edge range | 51 edges | 0.33 kcal/mol |
| EV-A71 outlier edges exceeding 2.0 kcal/mol | 51 edges | 5 of 51 |
| EV-A71 median single-replicate MBAR uncertainty | 153 edge-replicates | 0.07 kcal/mol |
| EV-A71 outlier edges vs free-leg failure test | 5 edges | 0 of 5 |
| EV-A71 replicate range vs adjacent overlap | 51 edges | -0.39 (R² = 0.15) |
| EV-A71 random removal beating outlier filter (registered after the data existed) | 529 draws unique (583 rows) | 121 of 583 |
| EV-A71 random removal mean Spearman change | 529 draws | -0.13 |
| EV-A71 permuted weights beating spread weights (registered after the data existed) | 1000 draws (3,000 rows) | 1687 of 3000 |
| EV-A71 replicate one vs experiment (Spearman rho) | 32 ligands | 0.70 (R² = 0.48) |
| EV-A71 replicate two vs experiment (Spearman rho) | 32 ligands | -0.06 (R² = 0.0037) |
| EV-A71 pooled vs experiment (Spearman rho) | 32 ligands | 0.54 (R² = 0.29) |
| EV-A71 pooled minus Rowan Spearman difference | 32 ligands | -0.13 |
| EV-A71 distinct GCMC seeds recover failing edges | 9 edges | 9 of 9; free-leg check 9 of 9 |
| EV-A71 distinct GCMC frames shift hydration sites | 25 ligands | 25 of 25 (12.24 sites) |
| EV-A71 pooled vs dry NAGL & within-ligand consistency | 32 ligands | 0.05 kcal/mol; consistency 0.73; partner shift -0.04 |
| 14-receptor burial B-factor standard | 14 receptors | 0.29 (R² = 0.08) |
| Hsp90 charge-neutral OpenFE staging & Stage-0 moves | 13 edges | 13 of 13 (Stage-0 moves 469.62) |
| Hsp90 dewetting MAE reduction & all-edge MAE shift | 6 edges | -0.96 kcal/mol (all-edge -0.54 kcal/mol) |
| Hsp90 dewetting Pearson correlation | 6 edges | 0.91 (R² = 0.82) |
| Hsp90 full-graph GCMC vs dry Pearson correlation | 13 edges | 0.64 (R² = 0.41); dry 0.46 (R² = 0.21) |
| Hsp90 end-water kinetic lock & dry dehydration | 13 edges | 0.89 (R² = 0.79); lock 0.89 (R² = 0.79); dry 13 of 13 |
| Hsp90 22-window staging & SPO moves | 15 tasks | 15 of 15 (1112.83; legs 385 of 385; cycles 8 of 9) |
| Hsp90 22-window overlap floor pass | 13 tasks | 13 of 13 (mean 0.07; C13-C17 gain 0.04) |
| Hsp90 22-window soft-core TI vs MBAR | 13 tasks | 0.99 (R² = 0.99) |
| Hsp90 22-window BAR vs MBAR | 13 tasks | 0.99 (R² = 0.99); diff 0.01 kcal/mol |
| Hsp90 22-window C13-to-C17 trapped-W903 bias | 6 tasks | 6.76 kcal/mol [+6.11, +7.46] (p = 0.0312) |

**Table S3 | Act three statistical verification ledger for strict 18-PDB cryptochrome curation, PME acceptance, GCI titrations, polarizable decompositions, and Trp399 dihedrals (registered after the data existed).** Lists known-answer and control outcomes.

| Claim description | N | Outcome |
|---|---|---|
| RCSB PDB admission (1.9 Å to 2.8 Å) | 18 structures | 18 of 18 |
| Non-PDB fixtures rejected | 8 fixtures | 0 of 8 |
| Unpublished structures excluded | 6 structures | 6 of 6 |
| Non-cofactor CRY2 minus CRY1 cavity volume | 17 structures | -39.33 Å³; holo free -9.80 Å³; holo waters -0.04 |
| Resolution vs whole-structure crystal waters | 17 structures | 0.60 (R² = 0.36) |
| CRY1 cavity vs free volume (geometric subtraction) | 8 structures | 0.90 (R² = 0.82) |
| CRY2 cavity vs free volume (geometric subtraction) | 5 structures | 1 (R² = 1) |
| CRY1 cavity vs GCMC waters | 8 structures | 0.38 (R² = 0.15) |
| CRY2 cavity vs GCMC waters | 5 structures | -0.80 (R² = 0.64) |
| Screened vs uniform coupled PME acceptance (7V8Z) | 8 seeds | 0.14 % |
| Screened vs 3D cavity coupled PME acceptance | 8 seeds | 0.06 % |
| Screened vs SPO-v1 coupled PME acceptance | 8 seeds | 0.07 % |
| Screened vs full-water weighting | 8 seeds | -0.08 % |
| SPO-v1 vs uniform sphere occupancy diff | 8 seeds | -0.24 waters |
| Screened SPO-v2 vs uniform finite-budget sphere occupancy diff | 8 seeds | -0.94 waters [-1.58, -0.34] |
| Blind screened CRY1 / CRY2 holo crystal water F1 | 496 candidate hydration sites / 501 candidate hydration sites | 0.20 / 0.18 (runs 10 of 10; gain 0.25 %) |
| Loch minus OpenMM grand finite-budget occupancy offset (band 1.5) | 7 grand parity runs | 2.73 waters [1.40, 4.15] |
| CRY1 per-crystal water F1 vs shuffled (registered after the data existed) | 8 structures | 0.40 vs 0.35 (diff 0.06) |
| CRY2 per-crystal water F1 vs shuffled (registered after the data existed) | 5 structures | 0.39 vs 0.30 (diff 0.09) |
| 44-window CRY1 / CRY2 monotonic step fraction | 24 titration curves / 48 titration curves | 1.00 / 1.00 (flux 0) |
| Short-schedule CRY1 / CRY2 low-B leak & archived flux | 7 / 3 pairs | 2.80 CRY1, 1.58 CRY2; archived 2.43 / 1.74 |
| CRY1 inner minus WE total & per-water GCI | 18 CRY1 conserved-site pairs | -11.33 kcal/mol / -0.30 kcal/mol (tasks 72 of 72; parity 0.99, 0.99) |
| CRY2 7EJ9 minus 4I6E B1/B2 & WA1 crowding shifts | 24 CRY2 pairs | 0.05 kcal/mol; 0.07 kcal/mol; first 0.31 kcal/mol; crowd -0.93, -9.72 kcal/mol |
| Apo 4I6E vs 6KX4 inner water & hydration diffs | 18 inner-site pairs | -1.66 / 7.90 kcal/mol (full -0.90, 3.76 kcal/mol; crowding -0.87 (R² = 0.75)) |
| CRY1 / CRY2 MACE vs UMA LOWO & B-factor parity | 40 pocket water sites / 28 pocket water sites | 0.98 (R² = 0.96), B-fac 0.20 / 0.99 (R² = 0.98), W02 0.97, B-fac 0.27 |
| CRY1 / CRY2 polarizable unsigned three-body magnitude | 66 pocket water sites / 28 pocket water sites | 0.36 kcal/mol / 0.46 kcal/mol (MM zero 28 of 28) |
| CRY1 / CRY2 signed first-shell three-body bridging | 31 pocket water sites / 15 pocket water sites | -0.14 kcal/mol / -0.19 kcal/mol |
| CRY1 / CRY2 pocket-residue LORO parity | 26 residues / 26 residues | 0.99 (R² = 0.98) / 0.95 (R² = 0.90) |
| CRY1 Trp399 / CRY2 Trp417 helical backbone lock | 10 structures / 8 structures | 10 of 10 / 8 of 8 |
| CRY1 Trp399 phi / psi SD & side-chain rotation step | 10 structures | 4.65 deg / 4.75 deg; step 57.10 deg |
| CRY1 Trp399 MD phi / psi locks & side-chain excess | 9 compounds | 0.99 / 0.99; excess 4.75 deg |
| Bound CRY1 published Kd count, heavy-vol, & LORO | 8 structures | 0 of 8; vol 0.90 (R² = 0.81); LORO -0.07 (R² = 0.0051) |

**Table S4 | Complete compound directory and statistical verification for all nominated Nagoya ITbM CRY1, CRY2, dual-isoform, and explicit-MD cohorts.** Lists every compound identifier in rank order.

| Cohort or verification claim | Count / N | Complete ordered ITbM compound IDs or adjudicated outcome |
|---|---|---|
| CRY1 7DLI network-gain top 10 | 10 compounds | ITBM-05169, ITBM-32191, ITBM-26136, ITBM-05954, ITBM-33220, ITBM-15725, ITBM-10512, ITBM-07686, ITBM-15608, ITBM-31979 |
| CRY1 7DLI ProLIF-mimic top 10 | 10 compounds | ITBM-07761, ITBM-06487, ITBM-09877, ITBM-04586, ITBM-13934, ITBM-13402, ITBM-07536, ITBM-13701, ITBM-13856, ITBM-14934 |
| CRY1 7DLI labile-displacement top 10 | 10 compounds | ITBM-31109, ITBM-11412, ITBM-10818, ITBM-13121, ITBM-17513, ITBM-26136, ITBM-07341, ITBM-00939, ITBM-01957, ITBM-02989 |
| CRY2 7V8Z/7EJ9 network-gain top 10 | 10 compounds | ITBM-12687, ITBM-33046, ITBM-09837, ITBM-13555, ITBM-18695, ITBM-33749, ITBM-11435, ITBM-15704, ITBM-05954, ITBM-12398 |
| CRY2 7V8Z ProLIF-mimic top 10 | 10 compounds | ITBM-06939, ITBM-11103, ITBM-14831, ITBM-07708, ITBM-15445, ITBM-28119, ITBM-06225, ITBM-08943, ITBM-10566, ITBM-10627 |
| CRY2 7V8Z/7EJ9 labile-displacement top 10 | 10 compounds | ITBM-12687, ITBM-33046, ITBM-09837, ITBM-13555, ITBM-18695, ITBM-32987, ITBM-06063, ITBM-05831, ITBM-18194, ITBM-19827 |
| Dual-isoform minimax Pareto shortlist | 10 compounds | ITBM-13188, ITBM-12395, ITBM-04960, ITBM-12844, ITBM-31978, ITBM-31624, ITBM-13296, ITBM-14082, ITBM-15966, ITBM-18453 |
| Paired 5.0 ns unrestrained trajectory cohort | 10 leads + 2 refs | CRY1: ITBM-12463, ITBM-12774, ITBM-07686, ITBM-26136, ITBM-15608, KL001; CRY2: ITBM-15704, ITBM-32987, ITBM-09932, ITBM-13863, ITBM-11435, SHP656 |
| C-alpha-restrained 27.5 ns trajectory cohort | 3 compounds (10 runs) | ITBM-14823 (CRY1 7DLI), ITBM-00155 (CRY1 7DLI, CRY2 7V8Z), ITBM-14400 (CRY1 7DLI, CRY2 7V8Z) |
| Retained negative-gain water-destabilized poses | 3 examples | ITBM-12702 (-14.59 kcal/mol CRY1); ITBM-12463 (-42.89 kcal/mol CRY2); ITBM-02005 (-33.60 kcal/mol CRY2) |
| Holo-onto-apo WA1/WA2 preservation & labile gap | 26 pairs | 26 of 26 WA kept (Kabsch 26 of 26); gap 3.19 |
| Translated 100 Å decoy zero-contact check | 8 checks | 8 of 8 |
| CRY1 / CRY2 ITbM positive ProLIF mimicry | 1446 compounds / 2348 compounds | 0.23 / 0.28 (size std 0.03, -0.07) |
| CRY1 / CRY2 ProLIF vs cutout orthogonality | 1446 compounds / 2348 compounds | -0.0085 (R² = 0.000073) / -0.02 (R² = 0.00026) |
| Crystal modulator self IFP & 3D shape unity | 6 comparisons | 1 / 1 (null 0.02) |
| CRY1 / CRY2 leads ProLIF & 3D shape vs shifted null | 14 comparisons / 14 comparisons | IFP 0.38 / 0.40; shape 0.31 / 0.37 |
| Dual-lead supermolecular half-cell non-PBC leakage & MACE/UMA parity | 16 quantum controls (4 compounds cutouts/isoform) | Leakage 16 of 16; CRY1 0.99 (R² = 0.99); CRY2 0.99 (R² = 0.99) |

**Table S5 | Explicit-water PDB trajectory verification (unrestrained paired cohort plus C-alpha-restrained runs) and empty-sphere refilling controls.** Covers 30 CRY1 and 28 CRY2 trajectories (6 paired complexes per isoform).

| Claim description | N | Outcome |
|---|---|---|
| CRY1 whole-protein trajectories | 30 runs | 30 of 30 |
| CRY1 WA1/WA2 high occupancy | 30 runs | 0.90 |
| CRY1 ProLIF retention vs start frame | 30 runs | 0.30 |
| CRY1 SPO vs dry retention delta | 6 complexes | 0.07 |
| CRY1 paired dry-minus-hydrated RMSD & hydrated-minus-dry WA1/WA2 | 6 compounds | RMSD 1.39 Å [-0.21, +3.14] (p = 0.344); WA 0.07 (p = 0.188) |
| CRY2 whole-protein trajectories | 28 runs | 28 of 28 |
| CRY2 WA1/WA2 high occupancy | 28 runs | 0.67 |
| CRY2 ProLIF retention vs start frame | 28 runs | 0.43 |
| CRY2 SPO vs dry retention delta | 6 complexes | 0.05 |
| CRY2 paired dry-minus-hydrated RMSD & hydrated-minus-dry WA1/WA2 | 6 compounds | RMSD 0.65 Å [-0.01, +1.39] (p = 0.219); WA -0.02 (p = 0.781) |
| Empty-sphere CRY1 anchor refill & RMSD margin | 6 compounds | Refill 0.84 [0.74, 0.92] (p = 0.0312); margin -0.87 Å |
| Empty-sphere CRY2 anchor refill & RMSD margin | 6 compounds | Refill 0.62 [0.46, 0.79] (p = 0.0312); margin 0.22 Å |
| CRY1 / CRY2 permuted-minus-real ligand RMSD | 30 runs / 28 runs | 3.04 Å / 3.98 Å (paired 3.10 Å, 3.83 Å; runs 24 of 24, 24 of 24) |
| Empty-sphere crystal controls (KL001 / SHP656) | 2 controls | 1.55 ± 0.08 Å / 1.14 ± 0.02 Å |
| Paired CRY1 WA1/WA2 occupancy (hyd vs dry) | 6 complexes | 0.94 ± 0.04 vs 0.88 ± 0.12 |
| Paired CRY2 WA1/WA2 occupancy (hyd vs dry) | 6 complexes | 0.63 ± 0.27 vs 0.65 ± 0.26 |
| Dual-lead receipt integrity & C-alpha RMSD distance ruler | 14 runs / 6 complexes | Receipts 14 of 14; distance ruler 3.25 Å |
| Dual-lead subset power-floor checks (below 6-unit floor) | 3 compounds per isoform | CRY1 occ 0.92, margin -1.20 Å; CRY2 occ 0.96, margin -2.43 Å |
| Combined CRY1 empty-sphere refill, protocol parity, & permuted RMSD | 9 compounds | Refill 0.87 (p = 0.00391); WA diff -0.02; RMSD diff 1.09 Å; margin -0.98 Å; ctrl 3.17 Å (p = 0.00391) |
| Combined CRY2 empty-sphere refill, protocol parity, & permuted RMSD | 9 compounds | Refill 0.73 (p = 0.00391); WA diff 0.04; RMSD diff 0.76 Å (p = 0.0391); margin -0.66 Å; ctrl 3.34 Å (p = 0.00391) |

**Table S6 | Retrospective 8-PDB CRY1 BEDROC20 size-confound disclosure (registered after the data existed) and 5-PDB CRY2 AUROC ablation checks.** Reports full statistical transparency for early recognition.

| Claim description | N | Outcome |
|---|---|---|
| BEDROC20 self-difference zero check | 127 Butina clusters | 0 |
| Hydrated cutout gain BEDROC20 | 127 Butina clusters | 0.11 |
| Dry GNINA CNN BEDROC20 | 127 Butina clusters | 0.62 |
| Negative heavy-atom BEDROC20 | 127 Butina clusters | 0 |
| Positive heavy-atom BEDROC20 (registered after the data existed) | 127 Butina clusters | 0.94 |
| Dry GNINA minus pos-heavy BEDROC20 (registered after the data existed) | 127 Butina clusters | -0.32 |
| Cluster-shuffled BEDROC20 control | 127 Butina clusters | 0.11 |
| Hydrated minus dry BEDROC20 delta | 127 Butina clusters | -0.51 |
| CRY2 holo hydrated AUROC | 123 Butina clusters | 0.58 |
| CRY2 holo dry CNN AUROC | 123 Butina clusters | 0.89 |

## Data and code availability

Benchmark structures came from the RCSB Protein Data Bank (https://www.rcsb.org) under codes 3RLP (Hsp90), 2ZFF (Thrombin), and 5I1Q (TAF1(2)). The 8-target Water-Set benchmark comprises BRD4 (5I88), CHK1 (2E9V), Hsp90-Kung (3RLP), Hsp90-Woodhead (2XJJ), Scytalone dehydratase (3STD), TAF1(2) (5I1Q), Thrombin (2ZFF), and Urokinase (1GJ7). Deposited CRY1 structures include 6KX4, 6KX5, 6KX6, 6KX7, 6LUE, 7D0M, 7D19, 7D1C, 7DLI, and 7WVA. Deposited CRY2 structures include 4I6E, 4I6G, 4MLP, 6KX8, 7D0N, 7EJ9, 7V8Y, and 7V8Z. Secondary sets comprise 15 PLA15 protein-ligand active-site complexes (10GS, 2CET, 2FVD, 2OBF, 2P4Y, 2VOT, 2VW5, 2XB8, 2YKI, 2ZX6, 3G0W, 3GNW, 3NOX, 3PE2, and 4GID) and 14 crystal water-placement receptors (all PLA15 codes except 3G0W). Enterovirus EV-A71 2A structures and affinities come from OpenBind on Zenodo (https://zenodo.org/records/20026661) and the Rowan RBFE repository (https://github.com/rowansci/openbind_ev_a71_rbfe). Simulation and sampling software is open-source: OpenFE (https://github.com/OpenFreeEnergy/openfe), OpenMM (https://github.com/openmm/openmm), Loch (https://github.com/OpenBioSim/loch), and grand (https://github.com/essex-lab/grand). Neural potentials and docking tools include MACE-POLAR-1M (https://github.com/ACEsuit/mace), UMA (https://github.com/facebookresearch/fairchem), GNINA (https://github.com/gnina/gnina), and Uni-pKa (https://github.com/dptech-corp/Uni-pKa). Cheminformatics and workflow tools include PoseBusters (https://github.com/maabuu/posebusters), ProLIF (https://github.com/chemosim-lab/ProLIF), RDKit (https://github.com/rdkit/rdkit), and Snakemake (https://github.com/snakemake/snakemake). Complete workflow scripts and Claimcheck ledger definitions reside in the project repositories (https://github.com/BenCree/csbrt-gcmc-fep and https://github.com/BenCree/claimcheck).

## References

1. Ladbury (1996). Just add water! The effect of water on the specificity of protein-ligand binding sites and its potential application to drug design. Chemistry & Biology. doi:10.1016/S1074-5521(96)90164-7
2. Abel, Young, Farid et al. (2008). Role of the active-site solvent in the thermodynamics of Factor Xa ligand binding. Journal of the American Chemical Society. doi:10.1021/ja0771033
3. Darby, Hopkins, Shimizu et al. (2019). Water networks can determine the affinity of ligand binding to proteins. Journal of the American Chemical Society. doi:10.1021/jacs.9b06275
4. Barillari, Taylor, Viner et al. (2007). Classification of water molecules in protein binding sites. Journal of the American Chemical Society. doi:10.1021/ja066980q
5. Schiebel, Gaspari, Wulsdorf et al. (2018). Intriguing role of water in protein-ligand binding studied by neutron crystallography on trypsin complexes. Nature Communications. doi:10.1038/s41467-018-05769-2
6. Kovalenko, Hirata (1999). Self-consistent description of a metal-water interface by the Kohn-Sham density functional theory and the three-dimensional reference interaction site model. Journal of Chemical Physics. doi:10.1063/1.478883
7. Nguyen, Kurtzman Young, Gilson (2012). Grid inhomogeneous solvation theory: hydration structure and thermodynamics of the miniature receptor cucurbit[7]uril. Journal of Chemical Physics. doi:10.1063/1.4733951
8. Woo, Dinner, Roux (2004). Grand canonical Monte Carlo simulations of water in protein environments. Journal of Chemical Physics. doi:10.1063/1.1784436
9. Ross, Bodnarchuk, Essex (2015). Water sites, networks, and free energies with grand canonical Monte Carlo. Journal of the American Chemical Society. doi:10.1021/jacs.5b07940
10. Ross, Russell, Deng et al. (2020). Enhancing water sampling in free energy calculations with grand canonical Monte Carlo. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.0c00660
11. Baumann, Horton, Henry et al. (2026). Large-scale collaborative assessment of binding free energy calculations for drug discovery using OpenFE. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.6c00089
12. Bodnarchuk (2016). Water, water, everywhere... It's time to stop and think. Drug Discovery Today. doi:10.1016/j.drudis.2016.05.009
13. McNutt, Francoeur, Aggarwal et al. (2021). GNINA 1.0: molecular docking with deep learning. Journal of Cheminformatics. doi:10.1186/s13321-021-00522-2
14. Bieniek, Cree, Pirie et al. (2022). An open-source molecular builder and free energy preparation workflow. Communications Chemistry. doi:10.1038/s42004-022-00754-9
15. Ackloo, Al-awar, Amaro et al. (2022). CACHE (Critical Assessment of Computational Hit-finding Experiments): a public-private partnership benchmarking initiative to enable the development of computational methods for hit-finding. Nature Reviews Chemistry. doi:10.1038/s41570-022-00363-z
16. Herasymenko, Silva, Abu-Saleh et al. (2025). CACHE Challenge \#2: targeting the RNA site of the SARS-CoV-2 helicase Nsp13. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.5c00535
17. Cree, Bieniek, Amin et al. (2025). Active learning driven prioritisation of compounds from on-demand libraries targeting the SARS-CoV-2 main protease. Digital Discovery. doi:10.1039/D4DD00343H
18. Adams (1974). Chemical potential of hard-sphere fluids by Monte Carlo methods. Molecular Physics. doi:10.1080/00268977400102551
19. Mezei (1987). Grand-canonical ensemble Monte Carlo study of dense liquid Lennard-Jones, soft spheres and water. Molecular Physics. doi:10.1080/00268978700101321
20. Samways, Bruce Macdonald, Essex (2020). grand: a Python module for grand canonical water sampling in OpenMM. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.0c00648
21. Hedges, Melling, Woods et al. (2024). loch: CUDA and OpenCL accelerated grand canonical Monte Carlo water sampling engine for OpenMM and Sire. https://github.com/OpenBioSim/loch.
22. Mölder, Jablonski, Letcher et al. (2021). Sustainable data analysis with Snakemake. F1000Research. doi:10.12688/f1000research.29032.2
23. Cree (2026). claimcheck: pre-registered statistical claim adjudication and provenance verification for computational workflows. https://github.com/BenCree/claimcheck.
24. Ross, Bruce Macdonald, Cave-Ayland et al. (2017). Replica-exchange and standard state binding free energies with grand canonical Monte Carlo. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.7b00738
25. Snurr, Bell, Theodorou (1993). Prediction of adsorption of aromatic hydrocarbons in silicalite from grand canonical Monte Carlo simulations with biased insertions. Journal of Physical Chemistry. doi:10.1021/j100153a051
26. Batatia, Baldwin, Kuryla et al. (2026). MACE-POLAR-1: a polarisable electrostatic foundation model for molecular chemistry. arXiv preprint arXiv:2602.19411. doi:10.48550/arXiv.2602.19411
27. Wood, Dzamba, Fu et al. (2025). UMA: a family of universal models for atoms. arXiv preprint arXiv:2506.23971. doi:10.48550/arXiv.2506.23971
28. Kung, Sinnema, Richardson et al. (2011). Design strategies to target crystallographic waters applied to the Hsp90 molecular chaperone. Bioorganic & Medicinal Chemistry Letters. doi:10.1016/j.bmcl.2011.04.130
29. OpenBind Consortium (2026). OpenBind structure-affinity data release: Enterovirus A71 (EV-A71) / Coxsackievirus A16 (CVA16) 2A protease. Zenodo. doi:10.5281/zenodo.20026661
30. Wagen (2026). OpenBind EV-A71 2A RBFE benchmark structures, poses, and Rowan relative binding free energy results. https://github.com/rowansci/openbind_ev_a71_rbfe.
31. Hirota, Lee, St. John et al. (2012). Identification of small molecule activators of cryptochrome. Science. doi:10.1126/science.1223710
32. Czarna, Berndt, Singh et al. (2013). Structures of Drosophila cryptochrome and mouse cryptochrome1 provide insight into circadian function. Cell. doi:10.1016/j.cell.2013.05.011
33. Xing, Busino, Hinds et al. (2013). SCF-FBXL3 ubiquitin ligase targets cryptochromes at their cofactor pocket. Nature. doi:10.1038/nature11964
34. Nangle, Xing, Zheng (2013). Crystal structure of mammalian cryptochrome in complex with a small molecule competitor of its ubiquitin ligase. Cell Research. doi:10.1038/cr.2013.136
35. Miller, Son, Aikawa et al. (2020). Isoform-selective regulation of mammalian cryptochromes. Nature Chemical Biology. doi:10.1038/s41589-020-0505-1
36. Miller, Srivastava, Nagai et al. (2021). Structural differences in the FAD-binding pockets and lid loops of mammalian CRY1 and CRY2 for isoform-selective regulation. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.2026191118
37. Miller, Kesherwani, Chan et al. (2022). CRY2 isoform selectivity of a circadian clock modulator with antiglioblastoma efficacy. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.2203936119
38. Bouysset, Fiorucci (2021). ProLIF: a library to encode molecular interactions as fingerprints. Journal of Cheminformatics. doi:10.1186/s13321-021-00548-6
39. Buttenschoen, Morris, Deane (2024). PoseBusters: AI-based docking methods fail to generate physically valid poses or generalise to novel sequences. Chemical Science. doi:10.1039/D3SC04185A
40. Bennett (1976). Efficient estimation of free energy differences from Monte Carlo data. Journal of Computational Physics. doi:10.1016/0021-9991(76)90078-4
41. Shirts, Chodera (2008). Statistically optimal analysis of samples from multiple equilibrium states. Journal of Chemical Physics. doi:10.1063/1.2978177
42. Beglov, Roux (1994). Finite representation of an infinite bulk system: solvent boundary potential for computer simulations. Journal of Chemical Physics. doi:10.1063/1.466711
43. Mezei (1980). A cavity-biased $(T, V, \mu)$ Monte Carlo method for the computer simulation of fluids. Molecular Physics. doi:10.1080/00268978000101971
44. Cracknell, Nicholson, Parsonage et al. (1990). Rotational insertion bias: a novel method for simulating dense phases of structured particles, with particular application to water. Molecular Physics. doi:10.1080/00268979000102241
45. Rosenbluth, Rosenbluth (1955). Monte Carlo calculation of the average extension of molecular chains. Journal of Chemical Physics. doi:10.1063/1.1741967
46. Siepmann, Frenkel (1992). Configurational bias Monte Carlo: a new sampling scheme for flexible chains. Molecular Physics.
47. Shelley, Patey (1995). A configuration bias Monte Carlo method for water. Journal of Chemical Physics. doi:10.1063/1.469017
48. Kříž, Řezáč (2020). Benchmarking of semiempirical quantum-mechanical methods on systems relevant to computer-aided drug design. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.9b01171
49. Kovács, Moore, Browning et al. (2025). MACE-OFF: short-range transferable machine learning force fields for organic molecules. Journal of the American Chemical Society. doi:10.1021/jacs.4c07099
50. Halle (2004). Biomolecular cryocrystallography: structural changes during flash-cooling. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.0308315101
51. Fraser, van den Bedem, Samelson et al. (2011). Accessing protein conformational ensembles using room-temperature X-ray crystallography. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.1111325108
52. Onufriev, Bashford, Case (2004). Exploring protein native states and large-scale conformational changes with a modified generalized Born model. Proteins. doi:10.1002/prot.20033
53. Mobley, Gilson (2017). Predicting binding free energies: frontiers and benchmarks. Annual Review of Biophysics. doi:10.1146/annurev-biophys-070816-033654
54. Bruce Macdonald, Cave-Ayland, Ross et al. (2018). Ligand-sensitive water networks: grand canonical Monte Carlo in alchemical free energy calculations. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.8b00614
55. Wahl, Smieško (2019). Assessing the predictive power of relative binding free energy calculations for test cases involving displacement of binding site water molecules. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.8b00826
56. Ge, Wych, Samways et al. (2022). Enhancing sampling of water rehydration on ligand binding: a comparison of techniques. Journal of Chemical Theory and Computation.
57. Ross, Lu, Scarabelli et al. (2023). The maximal and current accuracy of rigorous protein-ligand binding free energy calculations. Communications Chemistry. doi:10.1038/s42004-023-01019-9
58. Carugo, Bordo (1999). How many water molecules can be detected by protein crystallography?. Acta Crystallographica Section D: Biological Crystallography. doi:10.1107/S0907444998012086
59. Ernst, Clubb, Zhou et al. (1995). Demonstration of positionally disordered water within a protein hydrophobic cavity by NMR. Science. doi:10.1126/science.7892604
60. Spyrakis, Ahmed, Bayden et al. (2017). The roles of water in the protein matrix: a largely untapped resource for drug discovery. Journal of Medicinal Chemistry. doi:10.1021/acs.jmedchem.7b00057
61. Marcou, Rognan (2007). Optimizing fragment and scaffold docking by use of molecular interaction fingerprints. Journal of Chemical Information and Modeling. doi:10.1021/ci600342e
62. Young, Abel, Kim et al. (2007). Motifs for molecular recognition exploiting hydrophobic enclosure. Proceedings of the National Academy of Sciences.
63. Rasaiah, Garde, Hummer (2008). Water in nonpolar confinement. Annual Review of Physical Chemistry.
64. Liu, Quillin, Matthews (2008). Experimental phases reveal hydration of nonpolar cavities in T4 lysozyme. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.0806307105
65. Liu, Kokubo (2017). Exploring the stability of ligand binding modes to proteins by molecular dynamics simulations. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.7b00412
66. Guterres, Im (2020). Improving protein-ligand docking results with high-throughput molecular dynamics simulations. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.0c00057
67. Pan, Huang, Cho et al. (2003). Consideration of molecular weight during compound selection in virtual target-based database screening. Journal of Chemical Information and Computer Sciences. doi:10.1021/ci020055f
68. Verdonk, Berdini, Hartshorn et al. (2004). Virtual screening using protein-ligand docking: avoiding artificial enrichment. Journal of Chemical Information and Computer Sciences. doi:10.1021/ci034289q
69. Mysinger, Carchia, Irwin et al. (2012). Directory of useful decoys, enhanced (DUD-E): better ligands and decoys for better benchmarking. Journal of Medicinal Chemistry. doi:10.1021/jm300687e
70. Wallach, Heifets (2018). Most ligand-based classification benchmarks reward memorization rather than generalization. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.7b00403
71. Boyles, Deane, Morris (2020). Learning from the ligand: using ligand-based features to improve binding affinity prediction. Bioinformatics. doi:10.1093/bioinformatics/btz665
72. Tran-Nguyen, Jacquemard, Rognan (2020). LIT-PCBA: an unbiased data set for machine learning and virtual screening. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.0c00155
73. Kuhn (1955). The Hungarian method for the assignment problem. Naval Research Logistics Quarterly. doi:10.1002/nav.3800020109
74. Sun, Liu, Qu et al. (2019). Utility of B-factors in protein science: interpreting rigidity, flexibility, and internal motion and engineering thermostability. Chemical Reviews. doi:10.1021/acs.chemrev.8b00290
75. Olsson, Søndergaard, Rostkowski et al. (2011). PROPKA3: consistent treatment of internal and surface residues in empirical pKa predictions. Journal of Chemical Theory and Computation. doi:10.1021/ct100578z
76. Eastman, Swails, Chodera et al. (2017). OpenMM 7: rapid development of high performance algorithms for molecular dynamics. PLOS Computational Biology. doi:10.1371/journal.pcbi.1005659
77. Miller, Aikawa, Sugiyama et al. (2020). An isoform-selective modulator of cryptochrome 1 regulates circadian rhythms in mammals. Cell Chemical Biology. doi:10.1016/j.chembiol.2020.05.008
78. Luo, Zhou, Zhu et al. (2024). Bridging machine learning and thermodynamics for accurate pKa prediction. JACS Au. doi:10.1021/jacsau.4c00271
79. Butina (1999). Unsupervised data base clustering based on Daylight's fingerprint and Tanimoto similarity: a fast and automated way to cluster small and large data sets. Journal of Chemical Information and Computer Sciences. doi:10.1021/ci9803381
80. Rogers, Hahn (2010). Extended-connectivity fingerprints. Journal of Chemical Information and Modeling. doi:10.1021/ci100050t
81. Shoemake (1992). Uniform random rotations. Graphics Gems III.
82. Mey, Allen, Bruce Macdonald et al. (2020). Best practices for alchemical free energy calculations. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.2.1.18378
83. Truchon, Bayly (2007). Evaluating virtual screening methods: good and bad metrics for the early recognition problem. Journal of Chemical Information and Modeling. doi:10.1021/ci600426e
84. Grossfield, Patrone, Roe et al. (2019). Best practices for quantification of uncertainty and sampling quality in molecular simulations. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.1.1.5067
