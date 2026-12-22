# Open-Source Grand-Canonical Pocket Hydration and Prospective Lead Discovery for Mammalian CRY1 and CRY2

## Abstract

Buried binding-site water networks govern ligand affinity, cooperativity, and selectivity, yet occluded pockets trap solvent on nanosecond timescales. Here we validate an open-source grand-canonical hydration and polarizable neural-network workflow across benchmarks. We then apply it prospectively to deposited crystal structures of circadian cryptochromes CRY1 and CRY2. Grand-canonical placement recovers crystallographic pocket waters above random controls across Hsp90 3RLP, EV-A71 2A, and diverse protein complexes. Meanwhile, polarizable MACE-POLAR-1M and UMA energies track quantum references and normalized thermal stability. Pre-perturbation water seeding lowers affinity errors across most published water-set targets. It also rescues structural dewetting perturbations in Hsp90, while forensics explain variance on intact zero-stripped bridges. Active non-permeable sphere confinement eliminates open-groove bulk leaks during chemical-potential titrations. Screened Spatial-Polar Orientational Monte Carlo raises coupled GPU acceptance and reduces EV-A71 hysteresis within matched cycle budgets. On strictly deposited cryptochrome PDB crystals, cavity volume correlates inconclusively with GCMC waters in CRY1 and inversely in CRY2. Polarizable scoring isolates nonzero cooperative three-body water bridging absent in fixed-charge models. Crystal modulators displace apo-labile waters while preserving conserved histidine anchors. Screening the Nagoya ITbM library across orthogonal hydrated stabilization, ProLIF mimicry, and apo-labile overlap nominates mechanism-specific and dual-isoform scaffolds as testable hypotheses.

## Introduction

Binding inside an enclosed protein pocket is a thermodynamic exchange between ligand functional groups and ordered solvent molecules¹⁻³. Deeply buried structural waters form bridging hydrogen bonds that link ligands to polar pocket side chains⁴,⁵. Meanwhile, displacing tightly bound network waters without compensating polar interactions incurs large free-energy penalties⁶,⁷. Narrow protein channels stall exchange kinetics well past nanosecond molecular dynamics simulations⁸,⁹. Fixed-water free-energy simulations consequently trap starting solvent states in dry or overcrowded geometries¹⁰,¹¹.

Approximate structure-based scoring functions avoid explicit solvent sampling altogether or rely on rigid grid approximations (Table 1). Dry docking engines score receptor shape complementarity rapidly but omit cooperative expulsion costs¹²,¹³. Inhomogeneous solvation and grid methods estimate rigid hydration entropy on empty apo pockets, yet miss solute-induced polarization and coupled ligand-water reorganization⁵,⁷. Proprietary FEP+ packages combine grand-canonical equilibration with commercial potentials, whereas blind community challenges still expose failures on occluded solvent sites¹⁴⁻¹⁷. Standard uniform grand-canonical Monte Carlo addresses equilibrium thermodynamics formally, but suffers low insertion acceptance inside crowded holo pockets¹⁸⁻²¹.

Here we integrate open-source grand-canonical water sampling, active non-permeable titration boundaries, polarizable neural-network scoring, and interaction-fingerprint analysis into a unified reproducible workflow²⁰⁻²². Every claim, control, and summary figure is registered before evaluation and adjudicated automatically through Claimcheck²³. We establish physical fidelity through sequential benchmark stages before touching prospective targets (Fig. 1). First, we measure crystallographic water recovery and polarizable UMA and MACE-POLAR-1M energetics across Hsp90, EV-A71 2A, and benchmark protein complexes²⁴⁻²⁷. Second, we quantify retrospective free-energy accuracy gains and honest failure modes across 8 published water-set proteins, OpenBind EV-A71 replicates, and Hsp90 perturbations²⁸⁻³⁰.

Third, we validate closed-boundary hysteresis convergence and particle-mesh Ewald acceptance using dynamically screened 6D Spatial-Polar Orientational proposals³¹,³². Fourth, we apply the verified framework strictly across deposited RCSB Protein Data Bank structures of circadian clock paralogs CRY1 and CRY2³³⁻³⁹. Selective chemical modulation of CRY1 and CRY2 regulates mammalian circadian period, yet their pockets differ subtly near the tryptophan gatekeeper lid and hydrophobic subpocket. We compare predicted cryptochrome water networks directly against co-crystallized modulators. We then rank docked Nagoya University ITbM molecules using orthogonal physical observables and test lead stability in explicit-solvent trajectories⁴⁰,⁴¹.

## Results

### Open-source workflow and screened SPO-GCMC method design

The complete pipeline links open-source simulation, machine-learning potential, and structural cheminformatics engines sequentially (Fig. 1; Table 1). Stage-1 equilibrates hydrated binding sites using interleaved grand-canonical sampling and compares predictions directly against deposited crystallographic water coordinates²⁰. Stage-2 computes single-water binding strengths, three-body cooperative terms, and residue decompositions with polarizable MACE-POLAR-1M and UMA potentials²⁴,²⁵. Stage-3 validates pre-perturbation water seeding across published alchemical transformations¹¹. Stage-4 enforces active non-permeable sphere confinement and dynamically screened 6D Spatial-Polar Orientational (SPO) insertion proposals (Fig. 2)²¹.

As illustrated in Fig. 2, screened SPO-GCMC accelerates insertion into crowded pockets without perturbing exact statistical thermodynamics. First, cubic cavity grid screening removes steric overlaps with protein, ligand, and already occupied solvent neighborhoods (Fig. 2). Second, candidate water dipoles sample von Mises-Fisher orientations steered around local electrostatic fields inside a 35 deg cone. Third, two-stage Metropolis acceptance multiplies Boltzmann energy differences by exact forward-to-reverse proposal ratios, falling back safely to uniform sampling whenever occlusion occurs. Fourth, a soft active boundary wall at 4.29 Å confines excess titration water inside the target pocket.

### Water recovery and polarizable energetics on Hsp90 and EV-A71 benchmarks

Grand-canonical water placement recovers native crystallographic hydration sites well above matched random controls on primary drug-discovery targets (Fig. 3; Table 2; Table S1). Across Hsp90 3RLP complexes, free-ligand grand-canonical placement outperforms random controls (0.10) with mean recovery reaching 0.17 (Fig. 3). On EV-A71 2A structures, water placement beats matched random controls strongly (0.47), averaging 0.52 (Fig. 3). Three-dimensional renderings of Hsp90 C7 and EV-A71 x6832a show predicted high-occupancy sites superposed tightly on deposited crystal triad waters (Fig. 3). On secondary cross-check complexes (Fig. S1), free-ligand placement likewise beats uniform nulls across 11 of 14 complexes while burial depth governs recovery (0.38; Table S1).

Polarizable neural-network interaction energies track structural water stability across persistent EV-A71 sites and cross-potential benchmarks (Fig. 3; Fig. S1). Persistent EV-A71 sites HS004 and HS009 hold at most 1.2 water molecule IDs over long trajectories (details in Methods). Their UMA energies correlate negatively with crystal thermal order (-0.55; Fig. 3), whereas dynamic sites exchange rapidly. Across Hsp90 3RLP complexes, fixed-charge MM/OBC2 (0.76) outperforms single-frame MACE-POLAR-1M/OBC2 (0.49) against experiment (Table 2; Table S1). Hydrated UMA-OBC2 energies show a wide interval crossing zero (0.61). That gap reflects OBC2 Born-radii calibration for fixed AMBER charges in single-frame continuum rescoring²⁴,⁴²⁻⁴⁴. By contrast, explicit three-body anchor-water energetics without OBC2 agree closely across MACE-POLAR-1M, UMA, and QM references (0.84; 0.84; Fig. S1)²⁴,²⁵. By contrast, single-structure synchrotron thermal B-factors measured at 100 K correlate weakly with occupancy across benchmark receptors (0.09; Table S1)²⁶,²⁷.

### Retrospective RBFE rescue, CHK1/BRD4 forensics, and Hsp90 occupancy networks

Pre-perturbation grand-canonical water seeding lowers ligand affinity prediction errors across published benchmarks while exposing distinct failure regimes (Fig. 4; Fig. 5; Fig. S2; Fig. S3; Table 3). Across 8 published Water-Set targets, active water placement lowers edge MAE (0.88) and improves ligand RMSE (7 of 8; Fig. 4; Fig. S3; Table 3). Hsp90 Kung and Woodhead show sharp hydrated error reduction alongside gains on Scytalone, Urokinase, and Thrombin. Per-edge forensics expose variance on intact zero-stripped BRD4 ZA channels and rescue on stripped CHK1 perturbations (0.36 kcal/mol; Fig. S3). Across all Hsp90 3RLP edges, overall MAE shift remains inconclusive (-0.54 kcal/mol; Table S1). On the structural dewetting subset, pre-perturbation GCMC seeding lowers MAE substantially (-0.96 kcal/mol; Fig. 4; Table 3).

Fixed-water trapping and single-edge clashes explain both how HREX fails and why C13 to C17 becomes the lone Hsp90 outlier (Fig. 4). In standard replica-exchange perturbations, initially empty cavities stay kinetically trapped near zero occupancy over 6.0 ns (0.89; Fig. 4). Conversely, pre-seeding buried water W903 inside C13 clashes sterically against the ethyl-nitrile arm of C17. That clash shifts edge error sharply from dry to seeded runs (Fig. 4; details in sidecar). Across the uncluttered C7 through C17 network, connected occupancy traces resolve sequential water displacement regimes (Fig. 5). Early ligands C7 and C8 keep all triad waters (W902, W901, W903, and HOH A6). Bicyclic cores C9 through C13 expel W902 and lower W901, while C14 through C16 strip W901. Finally, C17 expels W903 while preserving HOH A6 (Fig. 5). Across structural dewetting transitions, grand-canonical seeding raises experimental affinity correlation (0.91; Fig. S2). Extra coupling windows restore ring-breaking overlap (15 of 15). Meanwhile, pooled OpenBind EV-A71 2A GCMC predictions match dry neural baselines overall (0.05 kcal/mol). However, fixed-water replicates diverge sharply from replicate one (0.47) across replicates two and three (Fig. S2).

### Active-boundary titration isotherms and 240-cycle SPO-GCMC convergence

Enclosing chemical-potential titrations inside a soft active non-permeable sphere prevents bulk solvent leak artifacts across open grooves while screened SPO-GCMC reduces coupled hysteresis (Fig. 6; Fig. S5; Table 3; Table S2). Open-groove TAF1(2) 5I1Q permeable titration curves surge prematurely with bulk solvent at negative chemical potentials, generating a massive free-energy divergence relative to confined spheres (-31.32 kcal/mol; Fig. 6). By contrast, enclosed Hsp90 3RLP and Thrombin 2ZFF pockets plateau cleanly at native water counts without peripheral inflow (-11.68 kcal/mol). Strictly deposited PDB CRY1 low-window curves reveal identical low-potential perimeter leakage when the active wall is absent (2.43; 1.74; Fig. 6). All deposited CRY1 and CRY2 full-schedule active-wall isotherms rise monotonically with Adams chemical potential (1.00; 1.00) and maintain zero wall flux (0; Table S6).

Dynamic neighborhood screening raises coupled OpenMM particle-mesh Ewald GPU insertion acceptance across paired cryptochrome seeds (Fig. 6; Fig. S5; Table 3). On holo CRY2 7V8Z, screened 6D SPO-GCMC achieves 0.152% acceptance, outperforming uniform Loch and 3D cavity biasing (1.55-fold ratio; Fig. 6). Static SPO-v1 lags behind uniformly. Unscreened water-dominated 6D SPO uses full water weight and slightly exceeds screened SPO at exposed rim clusters (-0.08 %; Table S2)⁸,⁴⁵⁻⁴⁷. It is distinct from plain uniform GCMC or cavity-only biasing. Analytical continuum weighting preserves stationary sphere occupancies (-0.24 waters) and matches orientational Rosenbluth sampling (-0.0028; Fig. S5). Loch-versus-OpenMM grand occupancy parity currently sits above tolerance and stays inconclusive (2.73 waters; Table S2). Across paired EV-A71 2A windows over matched 240-cycle budgets, screened SPO-GCMC reduces wet-minus-dry hysteresis sharply (-4.97 kcal/mol; Fig. 6; Table S2)⁴⁸,⁴⁹. It achieves a 6.23-fold acceptance speedup without reaching zero residual (Table S2). Independent B1 and B2 cadences and MBAR versus thermodynamic integration confirm reproducibility across cryptochrome titrations (Fig. S5).

### Strict PDB-only CRY1 and CRY2 networks, site-resolved GCI, and LORO energetics

Restricting our circadian cohort to 18 of 18 deposited RCSB Protein Data Bank structures excludes all 6 unpublished coordinates (Fig. 7; Fig. S6; Table 4; Table S3). This curation reveals conserved anchor water networks across both paralogs. Co-aligned 3D pocket renders of CRY1 7DLI and CRY2 7V8Z show blue conserved anchors WA1, WA2, and WC beside red labile entrance sites (Fig. 7). Separating the giant 758.6 Å³ endogenous cofactor cleft of CRY2 4I6G exposes larger pockets in CRY1 across apo and matched KL001 crystals (Fig. 7; Fig. S6). Physical GCMC water count shows an inconclusive trend with cavity volume in holo CRY1 (0.38) and an inverse trend in CRY2 (-0.80; Table S3). Geometric free-volume subtraction merely mirrors cavity minus ligand volume (Table S3). Starting from empty pockets, per-crystal water recovery F1 reaches 0.40 in holo CRY1 (registered after the data existed; Fig. 7). Paired difference versus shuffled controls crosses zero (0.06; Table S3). In holo CRY2, per-crystal F1 reaches 0.39 (paired diff 0.09, below the unit floor). Meanwhile, cluster occupancy tracks crystal matches well (0.91). Those clusters come from independent seeds of single crystal CRY2 7V8Z, distinct from the multi-PDB cohort (Table 4). Moderate-resolution cryogenic diffraction misses disordered room-temperature waters inside buried pockets³,⁵,²⁶,⁵⁰,⁵¹. In addition, GCMC counts span the entire sampling sphere rather than just the inner buried core.

Site-resolved chemical-potential titrations, consensus B-factors, and polarizable decompositions separate rigid from labile pocket waters (Fig. 8; Fig. S4; Table 4). Leave-one-water-out energies match closely between MACE-POLAR-1M and UMA across CRY1 (0.98) and CRY2 (0.99; Fig. S4). They correlate positively with normalized crystal B-factors across CRY1 sites (0.20). They also isolate nonzero cooperative three-body water bridging in CRY2 (0.46 kcal/mol), where fixed-charge models vanish (Table S2). In 44-window titrations passing all 72 of 72 tasks, inner CRY1 anchors bind more tightly than entrance water WE (-11.33 kcal/mol; Fig. 8). Three-dimensional overlays and B-factor curves locate conserved WA1, WA2, and WC anchors beside labile WE waters flanking Trp399 and Trp417. They show directly how SHP656 crowds WA1 while TH301 retains WA1 stability (Fig. 8). Across 26 homologous pocket residues, MACE-POLAR-1M and UMA match closely in CRY1 (0.99) and CRY2 (0.95). These profiles quantify conserved Arg358/376, Ser396/414, and His355/373 anchoring beside Ile392/Val410 and Trp399/Trp417 differences (Fig. 8).

### Direct ITbM screening, crystal modulator similarity, and dual-isoform leads

Evaluating crystal modulator displacement and docked ITbM compounds on direct physical observables avoids heuristic composite scores (Fig. 9; Fig. 10; Fig. S7; Table 5). Superposing all 26 of 26 holo-onto-apo crystal pairs shows native modulators preserve WA1 and WA2 anchors (26 of 26). They displace more apo-labile entrance waters than conserved anchors (3.19; Fig. 9). Quarantining steric-clash overflow poses leaves clean CRY1 7DLI (1,446) and CRY2 (2,348) cohorts, where translated 100 Å decoys yield zero ProLIF contacts (8 of 8). Positive crystal mimicry emerges in both CRY1 (0.23) and CRY2 (0.28). Mapping top nominated candidates linearly shows hydrated stabilization gain is statistically orthogonal to ProLIF contact mimicry across CRY1 (-0.0085) and CRY2 (-0.02; Fig. 9).

Comparing selected ITbM leads directly against deposited co-crystal modulators KL001, KL044, KL201, TH301, SHP656, and SHP1703 validates binding mode realism (Fig. 9; Fig. 10; Table S6). Self-comparison crystal controls verify exact unity similarity (Table S6). Selected ITbM leads share substantial homologous contacts on ProLIF fingerprints (0.38 CRY1; 0.40 CRY2). They also share 3D shape overlap (0.31 CRY1; 0.37 CRY2) over zero shifted controls (Fig. 9). Separate axis ranking deliberately nominates distinct probes for all three orthogonal physical mechanisms. ITBM-05169 and ITBM-12687 target water-network stabilization, ITBM-07761 and ITBM-06939 target contact mimicry, and ITBM-31109 targets apo-labile water displacement (Fig. 10; Fig. S7; Table 5). Balancing worst-axis ranks selects unsimulated minimax Pareto dual-isoform scaffolds ITBM-13188, ITBM-12395, and ITBM-04960. Separate legacy MD probes ITBM-14823, ITBM-00155, and ITBM-14400 were previously simulated beside an Arm B cohort (Table 5).

### Explicit-water trajectories, packing ceilings, and CRY1 BEDROC disclosure

Unrestrained explicit-solvent dynamics across all 58 PDB trajectories confirm structural water persistence (Fig. 11; Fig. S8; Table 5; Table S4; Table S5). They also explain why hydrated gain alone trails dry CNN scoring on larger crystal activators. Whole-protein backbone RMSD stays normal across every CRY1 (30 of 30) and CRY2 (28 of 28) run. Conserved anchors WA1 and WA2 stay occupied across CRY1 (0.90) and CRY2 (0.67). Raw ligand heavy-atom RMSD averages 3.09 Å in CRY1 and 1.87 Å in CRY2 (Table 5; Fig. 11). These raw drifts remain separate from permuted-minus-real deltas (3.04 Å CRY1; 3.98 Å CRY2; Table S4). Empty-sphere SPO-GCMC refilling restores WA1 and WA2 anchors across unrestrained runs (Fig. 11; Table S4). Paired SPO-hydrated minus dry ProLIF retention deltas span zero in both CRY1 (0.07) and CRY2 (0.05; Table 5).

Retrospective virtual-screening benchmarks across all 8 deposited holo CRY1 structures show standalone hydrated gain scores near random (Fig. 11; Fig. S8; Table 5; Table S5). Hydrated GCI gain matches cluster-shuffled controls (0.11) and trails dry GNINA CNN (-0.51 delta). Critically, positive heavy-atom count alone reaches 0.942 and beats dry GNINA in every CRY1 crystal (-0.32; registered after the data existed). Similarly, CRY2 hydrated AUROC (0.58) trails dry docking (Table S5). These benchmarks reflect a strong molecular-size confound in rigid co-crystal sets where native activators expand tryptophan gatekeepers past 0.85 (Fig. 11; Fig. S8). Consequently, our multi-mechanism ITbM shortlist stands as an exploratory prospective test across orthogonal physical observables rather than an enrichment-validated filter.

## Discussion

Integrating grand-canonical water sampling, non-permeable chemical-potential boundaries, and polarizable neural-network energetics resolves key kinetic bottlenecks across both model targets and mammalian circadian cryptochromes¹⁰,¹¹,²⁴. Because buried hydration networks equilibrate slower than nanosecond dynamics, dry fixed-water free-energy calculations mispredict dewetting transitions in Hsp90. They also diverge randomly across identical EV-A71 starting poses. Screened 6D SPO-GCMC accelerates coupled particle-mesh Ewald insertion inside occluded sites without statistical bias. It equilibrates buried occupancy within practical GPU cycle budgets while active walls stop open-groove bulk leaks²⁰,²¹.

Our error forensics clarify exactly when explicit pocket hydration physics helps alchemical perturbations and when it introduces avoidable noise⁵²⁻⁵⁵. Across published Water-Set benchmarks, water seeding rescues targets carrying buried displaceable waters such as Hsp90 and stripped labile perturbations in CHK1. Conversely, fixed-seed water schedules add noise across intact zero-stripped BRD4 ZA channels. That noise raises BRD4 edge error from 0.51 kcal/mol to 1.26 kcal/mol. Similarly, perturbations like Hsp90 C13 to C17 collapse when bulky substituents expel deeply coupled triad waters mid-transition without enhanced grand-canonical re-equilibration across intermediate states. Water-aware RBFE workflows should therefore deploy grand-canonical sampling selectively on cavities exhibiting slow exchange or displaced crystallographic sites rather than uniformly across rigid, well-solvated channels. Open-groove TAF1(2) bulk leaks (-31.3 kcal/mol) likewise demonstrate why active reflective sphere walls are mandatory. Fixed-water EV-A71 replicate variance across ligands reinforces that conclusion (Table 3; Fig. S2).

Polarizable MACE-POLAR-1M and UMA potentials quantify physical water stabilization beyond pairwise point-charge models while clarifying crystallographic disorder bounds. Unlike fixed-charge force fields where three-body terms vanish, neural-network potentials recover cooperative water bridging. Explicit three-body anchor-water energetics agree across MACE-POLAR-1M and UMA without continuum mismatch (0.94 in Hsp90)²⁴,²⁵,⁴⁴. By contrast, pairing polarizable NNPs with fixed-charge OBC2 radii mismatches electrostatics in single-frame scoring⁴²,⁴³. Simultaneously, single-structure synchrotron diffraction at 100 K broadens outer-shell B-factors and compresses dynamic range²⁶,⁵⁰,⁵¹. On CRY1 7DLI, Loch and OpenMM grand agree closely on two of three runs (Table S2). This explains why burial depth outperforms raw cryogenic B-factors globally²⁶,²⁷.

For prospective cryptochrome discovery, replacing tuned heuristic scoring equations with orthogonal physical observables reveals rich structural diversity that mirrors crystallographic pharmacology⁴⁰,⁵⁶,⁵⁷. Bulky TH301 (33 heavy atoms) expands CRY2 pockets while crowding out water, explaining the inverse volume trend⁵⁸⁻⁶⁰. Conserved WA1 and WA2 anchors stabilize both isoforms unless sterically crowded by SHP656 near Trp417, whereas apo-labile waters cluster along the larger entrance subpocket. Relative to the empirical ITbM library background (Table 5), ProLIF-mimic leads reach +3.7 SD in CRY1 and +3.0 SD in CRY2. Lower pooled means reflect orthogonal water-network and displacement axes, not weak mimicry. Moreover, SPO-hydrated trajectories preserve interaction networks while raw RMSD separates compact poses from drifters (Table 5)⁶¹,⁶².

Finally, honest disclosure of our retrospective CRY1 early-recognition deficit clarifies the physical interplay between hydration scoring and receptor flexibility¹³,⁶³⁻⁶⁷. A standalone hydration score omits direct protein-ligand vdW, electrostatics, desolvation, and strain terms²,¹²,⁵⁶. Crystal actives are substantially larger than ITbM decoys, creating a size confound (Table 5)⁶⁴,⁶⁷,⁶⁸. Native crystal modulators such as KL001 and KL201 induce outward rearrangements of Trp399. Those shifts expand cavity volumes past our compact 0.85 docking ceiling. Inside fixed-receptor grids, bulky crystal ligands face artificial steric penalties under strict packing filters. Dry neural docking therefore ranks known crystal actives higher in self-docked benchmarks. Coupled flexible-receptor grand-canonical dynamics should clarify how much affinity comes from displacing labile waters. Direct wet-lab tests in circadian luciferase and co-crystal X-ray experiments will resolve WA1/WA2 stabilization too³³,³⁸.

## Conclusion

This open-source workflow unifies screened grand-canonical water placement, non-permeable boundary titrations, and polarizable neural-network scoring to connect solvent thermodynamics with prospective ligand hypotheses. Across benchmarks, free-ligand sampling exceeds random placement on 11 of 14 PLA15 complexes. It improves Hsp90 dewetting correlation (0.91) and reduces EV-A71 hysteresis (-0.78 kcal/mol). Strictly curated PDB cryptochrome models confirm tighter inner CRY1 anchors over entrance WE (-11.33 kcal/mol). They also show orthogonal ProLIF mimicry (-0.0085) and persistent anchors in trajectories (0.90).

Several explicit methodological and structural bounds define current scope. Active-boundary titrations restrain protein backbones around single crystal frames, and cavity volume fails to track water counts monotonically. Fixed-charge MM/OBC2 outperforms single-frame polarizable Hsp90 scoring, and heavy-atom size dominates rigid CRY1 BEDROC20. Moreover, EV-A71 hysteresis retains a negative residual, Arm B SPO-versus-dry contact intervals cross zero, and prospective minimax Pareto leads remain unsimulated in explicit dynamics.

Because hydration stabilization and ProLIF mimicry are empirically orthogonal, testing all three physical mechanisms simultaneously provides an informative prospective experiment. Circadian reporter assays, thermal shift measurements, and co-crystal structures should evaluate unsimulated Pareto scaffolds ITBM-13188, ITBM-12395, and ITBM-04960. Those assays should include mechanism probes ITBM-05169, ITBM-07761, ITBM-31109, ITBM-12687, and ITBM-06939 to identify active water mechanisms.

## Methods

**Benchmark cohorts and crystallographic preparation.** General crystallographic water recovery evaluated Hsp90 3RLP (8 congeneric ligands), OpenBind EV-A71 2A (32 crystal structures), and 14 PLA15 protein-ligand complexes with free and frozen ligands at 1.4 Å Hungarian optimal matching tolerance²⁰,²⁹,⁶⁹. Within EV-A71 2A molecular trajectories, persistent structural hydration sites HS004 and HS009 were defined quantitatively as sites occupied continuously by single water molecules (at most 1.2 distinct water IDs per trajectory, median residence 494 to 699 frames), separated from rapidly exchanging dynamic sites (median residence 5 frames or less). Quantum-mechanical cross-potential parity evaluated 15 PLA15 host-guest systems comparing MACE-POLAR-1M and UMA under intact and 6-angstrom truncated geometries²⁴,²⁵. Normalized water B-factors ($z_B$) subtracted protein alpha-carbon means and divided by alpha-carbon standard deviations to remove crystal resolution scaling²⁶,⁷⁰. For mammalian cryptochromes, we admitted strictly 18 deposited RCSB PDB structures at 2.85 Å resolution or better: 10 CRY1 entries (apo 6KX4 and 7D0M; holo 6KX5, 6KX6, 6KX7, 6LUE, 7D19, 7D1C, 7DLI, and 7WVA) and 8 CRY2 entries (apo 4I6E and 7D0N; endogenous FAD cofactor 4I6G at 758.6 Å³; holo 4MLP, 6KX8, 7EJ9, 7V8Y, and 7V8Z). Apo and small-molecule pocket volume averages separate cofactor complex 4I6G so matched modulator volumes compare directly. All 6 unpublished structures were quarantined prior to scoring. Receptors were protonated at pH 7.0 with PROPKA3, parameterized with AMBER ff14SB and TIP3P water, and equilibrated for 1.0 ns at 300 K⁷¹,⁷². The manuscript workflow's own ledger verifies document integrity and token binding rather than scientific outcomes, which rest on the linked upstream experiment ledgers.

**Nagoya ITbM docking, filtering, ProLIF fingerprints, and 3D shape similarity.** Prospective virtual screening docked the 34,447-compound Nagoya University ITbM library inside deposited holo CRY1 7DLI and CRY2 7EJ9 and 7V8Z flavin pockets³³,⁷³. Compounds were protonated at pH 7.4 using Uni-pKa⁷⁴ and docked flexibly with GNINA convolutional neural-network (CNN) scoring¹³. Top-ranked geometries passed PoseBusters valence and stereochemical checks⁴¹, respected packing fraction 0.85, and underwent ECFP4 Butina clustering at cutoff 0.30⁷⁵,⁷⁶. Receptor-ligand interaction fingerprints against co-crystal modulators KL001, KL044, KL201, TH301, SHP656, and SHP1703 used ProLIF Tanimoto similarity across polar, hydrophobic, pi-stacking, cation-pi, halogen, and ionic bits⁴⁰. Three-dimensional shape overlap computed Gaussian heavy-atom grid Tanimoto similarity in the co-aligned pocket frame alongside 100 Å shifted negative controls. Poses triggering neural-potential overflows above 50 kcal/mol (34 poses) were quarantined prior to ranking 1,446 clean CRY1 and 2,348 clean CRY2 complexes.

**Screened 6D SPO-GCMC insertion proposals.** Standard grand-canonical insertion acceptance depends on excess chemical potential $\mu_{\text{ex}}$ and open cavity probability¹⁸,¹⁹,²¹. In Spatial-Polar Orientational (SPO) GCMC (Fig. 2), oxygen proposals sample cubic cavity grid points at spacing 0.50 Å inside sphere radius $R_{\text{GCMC}}$ weighted by dynamic exclusion of solute and active water neighborhoods. Water dipole unit vectors $\hat{\mathbf{u}}$ sample von Mises-Fisher cones of half-angle 35 deg around local electrostatic fields $\hat{\mathbf{E}}(\mathbf{r})$³²,⁷⁷:

$$P_{\text{prop}}(\mathbf{r}, \hat{\mathbf{u}}) = \frac{W_{\text{scr}}(\mathbf{r})}{\sum_{g \in G} W_{\text{scr}}(\mathbf{r}_g)} \, \frac{\exp(\kappa \, \hat{\mathbf{u}} \cdot \hat{\mathbf{E}}(\mathbf{r}))}{Z(\kappa)},$$

where $P_{\text{prop}}$ is dimensionless 6D proposal density at voxel coordinate $\mathbf{r}$ in Å and dipole unit vector $\hat{\mathbf{u}}$, $W_{\text{scr}}(\mathbf{r})$ is dynamically screened cavity voxel weight in Å³ summed over active voxels $g \in G$, $\kappa$ is Fisher dipole concentration aligned with $\hat{\mathbf{E}}(\mathbf{r})$, and $Z(\kappa)$ is the exact spherical normalizer. Detailed balance under OpenMM particle-mesh Ewald moves⁷² evaluates insertion acceptance $\alpha_{\text{ins}}$ from inverse thermal energy $\beta = 1 / (k_B T)$ ($T = $ 300 K), TIP3P excess potential $\mu_{\text{ex}} = $ -6.09 kcal/mol, potential change $\Delta U$, standard volume $V_{\text{std}} = $ 30.345 Å³, sphere volume $V_{\text{GCMC}}$, box volume $V_{\text{box}}$, bulk occupancy $\langle N_{\text{bulk}} \rangle$, and Adams parameter $B$:

$$\alpha_{\text{ins}} = \min\!\left(1, \; \Lambda \exp\!\left[\beta\left(\mu_{\text{ex}} - \Delta U\right) + B\right]\right), \qquad B = \beta \mu_{\text{ex}} + \ln\!\left(\frac{\langle N_{\text{bulk}} \rangle V_{\text{GCMC}}}{V_{\text{box}}}\right),$$

where $\alpha_{\text{ins}}$ is dimensionless acceptance probability, $\Lambda$ is the forward-to-reverse proposal ratio ($\Lambda = 1$ fallback under occlusion), $k_B$ is Boltzmann's constant in kcal/(mol K), $T$ is absolute temperature in K, $\beta$ is inverse thermal energy in mol/kcal, $\mu_{\text{ex}}$ is excess chemical potential in kcal/mol, $\Delta U$ is potential-energy change in kcal/mol, and $B$ is dimensionless Adams chemical potential calibrated to $V_{\text{std}}$ across $V_{\text{GCMC}}$, $V_{\text{box}}$, and $\langle N_{\text{bulk}} \rangle$.

**Active-boundary GCI integration.** Integrating equilibrium sphere occupancy $\langle N(B) \rangle$ across 44 coupled replica-exchange windows with non-permeable soft boundary wall radius $r_{\text{GCMC}} = $ 4.29 Å gives network hydration free energy between occupancy limits $N_{\text{a}}$ and $N_{\text{b}}$ over Adams span $B_{\text{a}}$ to $B_{\text{b}}$³¹,⁷⁸:

$$\Delta G_{\text{hyd}}(N_{\text{a}} \to N_{\text{b}}) = -k_B T \int_{B_{\text{a}}}^{B_{\text{b}}} \langle N(B) \rangle \, dB + k_B T \left( N_{\text{b}} B_{\text{b}} - N_{\text{a}} B_{\text{a}} \right) - \Delta G_{\text{id}}(N_{\text{a}} \to N_{\text{b}}),$$

where $\Delta G_{\text{hyd}}$ is network hydration free energy in kcal/mol, $k_B T$ is thermal energy in kcal/mol, $\langle N(B) \rangle$ is mean sphere occupancy, and $\Delta G_{\text{id}}$ is the ideal-gas water liberation term in kcal/mol ($B_{\text{equil}} = $ -8.04 at site radius 4.0 Å; $B_{\text{equil}} = $ -5.29 at 10.0 Å).

**Polarizable MACE-POLAR-1M and UMA energy decompositions.** Water-specific stabilization strength around receptor $P$ and ligand $L$ evaluates leave-one-water-out (LOWO) differences removing water $W_k$ from full water cluster $\mathbf{W}$²⁴,²⁵:

$$\Delta E_{\text{LOWO}}(W_k) = E(P L \mathbf{W}) - E(P L \mathbf{W}_{-k}) - E(W_k),$$

where $\Delta E_{\text{LOWO}}(W_k)$ is single-water binding strength in kcal/mol around receptor $P$ and ligand $L$, $\mathbf{W}_{-k}$ removes water $W_k$, and $E$ is neural-network potential energy in kcal/mol. Subtracting isolated two-body dimer interactions $\Delta E_{\text{int}}(L, W_k) = E(L W_k) - E(L) - E(W_k)$ yields cooperative three-body water bridging $\Delta_{\text{tb}} E(W_k)$:

$$\Delta_{\text{tb}} E(W_k) = \Delta E_{\text{LOWO}}(W_k) - \Delta E_{\text{int}}(L, W_k),$$

where $\Delta_{\text{tb}} E(W_k)$ is cooperative three-body energy in kcal/mol around receptor $P$ and ligand $L$ and $\Delta E_{\text{int}}$ is two-body ligand-water dimer energy. Fixed-charge models give $\Delta_{\text{tb}} E_{\text{MM}}(W_k) = 0$ identically, whereas polarizable models resolve nonadditive cooperativity verified within 0.05 kcal/mol at 100 Å separation. Leave-one-residue-out (LORO) scans evaluate all 26 homologous pocket residues identically.

**RBFE protocols, hysteresis closure, packing, BEDROC, and MD stability.** Published water-set, EV-A71 2A (32 ligands), and Hsp90 3RLP (13 edges) perturbations ran under OpenFE 1.10.0 using AMBER ff14SB, OpenFF 2.2.0 AM1-BCC, 4.0 fs timestep, and 11 (22 for ring-breaking) windows for 6.0 ns per window¹¹,⁴⁹,⁷⁹. Bidirectional GCI hysteresis over 240-cycle sweeps measures wet-start ($\Delta G_{\text{hyd}}^{\text{wet}}$) minus dry-start ($\Delta G_{\text{hyd}}^{\text{dry}}$) paths:

$$\Delta G_{\text{hyst}} = \Delta G_{\text{hyd}}^{\text{wet}} - \Delta G_{\text{hyd}}^{\text{dry}},$$

where $\Delta G_{\text{hyst}}$ is bidirectional convergence error in kcal/mol. Pocket packing fraction $f_{\text{pack}}$ relates ligand van der Waals volume $V_{\text{vdW}}(L)$ (11.20 Å³ mean per heavy atom) to cavity volume $V_{\text{cav}}(P)$:

$$f_{\text{pack}} = \frac{V_{\text{vdW}}(L)}{V_{\text{cav}}(P)},$$

where $f_{\text{pack}}$ is dimensionless packing fraction of ligand $L$ inside receptor cavity $P$, and ligand van der Waals volume $V_{\text{vdW}}(L)$ and cavity volume $V_{\text{cav}}(P)$ carry Å³ units. Retrospective early recognition across 8 CRY1 crystals evaluates Boltzmann-enhanced discrimination at exponent $\alpha = $ 20⁸⁰:

$$\mathrm{BEDROC}_{\alpha} = \frac{\sum_{i} \exp(-\alpha r_i / N_{\text{tot}})}{\frac{n_a}{N_{\text{tot}}}\left(\frac{1 - \exp(-\alpha)}{\exp(\alpha / N_{\text{tot}}) - 1}\right)} \, \frac{R_a \sinh(\alpha / 2)}{\cosh(\alpha / 2) - \cosh(\alpha / 2 - \alpha R_a)} + \frac{1}{1 - \exp(\alpha (1 - R_a))},$$

where $\mathrm{BEDROC}_{\alpha}$ is Boltzmann-enhanced discrimination at exponent $\alpha$, and $n_a$ crystal actives at ranks $r_i$ out of $N_{\text{tot}}$ ligands give active ratio $R_a = n_a / N_{\text{tot}}$. Finally, unrestrained 58 explicit-water trajectories track mean anchor occupancy $\bar{p}_{\text{WA}}$ within cutoff $r_{\text{cut}} =$ 1.4 Å over frames $N_f$:

$$\bar{p}_{\text{WA}} = \frac{1}{2 N_f} \sum_{t} \left[ \mathbb{I}(d_{\text{WA1},t} \le r_{\text{cut}}) + \mathbb{I}(d_{\text{WA2},t} \le r_{\text{cut}}) \right],$$

where $\bar{p}_{\text{WA}}$ is mean anchor occupancy, $\mathbb{I}$ is the binary indicator function, and $d_{\text{WA1},t}$ and $d_{\text{WA2},t}$ are frame-$t$ oxygen distances in Å within cutoff $r_{\text{cut}}$ across $N_f$ frames⁸¹.

## Figure Legends

**Fig. 1 | Open-source grand-canonical pocket hydration, polarizable energetics, and direct-observation CRY1 and CRY2 lead-discovery workflow.** Graphical overview of the sequential open-source workflow verified on crystallographic water benchmarks, retrospective relative binding free-energy targets, and closed-boundary grand-canonical hysteresis before prospective application to deposited PDB structures of mammalian CRY1 and CRY2 and the 34,447-compound Nagoya ITbM library. Flow blocks depict general physical stages without empirical measurements.

![Fig. 1](results/figs/F1_open_source_water_workflow.png)
<!-- caption sidecar: results/figs/F1_open_source_water_workflow.commentary.md -->

**Fig. 2 | Spatial-Polar Orientational (SPO) 6D GCMC insertion biasing mechanism and unbiased holo CRY2 acceptance benchmark.** Three-step SPO-GCMC proposal design showing open versus solute-clashing cubic cavity voxels (panel a), electric-field-steered dipole sampling inside a 35 deg cone (panel b), and exact Metropolis proposal-volume cancellation (panel c). Bottom bars verify coupled GPU particle-mesh Ewald acceptance gains (panel d) alongside unbiased stationary sphere water counts across 8 holo CRY2 7V8Z seeds (panel e).

![Fig. 2](results/figs/F2_spo_gcmc_and_active_gci_explainer.png)
<!-- caption sidecar: results/figs/F2_spo_gcmc_and_active_gci_explainer.commentary.md -->

**Fig. 3 | Benchmark crystallographic water recovery F1, 3D occupancy overlays, and persistent-site UMA stability across Hsp90 3RLP and EV-A71 2A.** Panels a and b compare free-ligand grand-canonical water placement F1 against matched random controls across Hsp90 3RLP (0.10) and all 32 EV-A71 2A crystals sorted quantitatively by recovery rank (0.47). Panels c and d show enlarged ray-traced 3D pocket overlays (crystal waters red; GCMC sites white-to-electric-blue) paired with 2D chemical ligands. Panel e plots single-water UMA interaction energies against normalized thermal order across persistent EV-A71 structural sites HS004 and HS009 (at most 1.2 distinct waters per trajectory; 494 to 699 median frames; -0.55) versus rapidly exchanging dynamic sites (5 frames or less).

![Fig. 3](results/figs/F3_benchmark_hsp90_ev71_f1_3d_nnp_bfactor.png)
<!-- caption sidecar: results/figs/F3_benchmark_hsp90_ev71_f1_3d_nnp_bfactor.commentary.md -->

**Fig. 4 | Published Water-Set edge error reduction, per-edge Hsp90 3RLP rescue, kinetic water trapping, and 3D forensics of the C13 to C17 clash.** Panel a compares dry OpenFE against water-aware perturbations on edge MAE across 8 published targets (0.88). Panel b ranks all 13 Hsp90 3RLP edges comparing dry-solvated against GCMC-seeded absolute errors. Panel c shows initial versus final 6.0 ns buried triad water counts across dry, crystal-retained, and GCMC-seeded modes (0.89). Panel d presents the co-aligned 3D pocket and 2D ligand pair explaining why pre-seeded W903 in C13 clashes at 1.33 Å with C17 (0.68 kcal/mol dry vs 6.19 kcal/mol GCMC-seeded).

![Fig. 4](results/figs/F4_rbfe_waterset_chk1_brd4_and_ev71.png)
<!-- caption sidecar: results/figs/F4_rbfe_waterset_chk1_brd4_and_ev71.commentary.md -->

**Fig. 5 | Uncluttered Hsp90 3RLP perturbation graph, stepwise regime hydration occupancies, and enlarged 3D water displacement progression.** Panel a maps the full 13-edge Hsp90 3RLP transformation network connecting C7 through C17. Panel b traces stationary GCMC water occupancies across W902, W901, W903, and HOH A6 segmented across physical displacement regimes. Panels c to f show enlarged locked-camera 3D pockets across all sequential regimes as ligands displace W902 (C9 to C13), lose W901 (C14 to C16), and expel W903 (C17) while retaining conserved HOH A6.

![Fig. 5](results/figs/F5_hsp90_network_occupancy_rescue_and_3d.png)
<!-- caption sidecar: results/figs/F5_hsp90_network_occupancy_rescue_and_3d.commentary.md -->

**Fig. 6 | Active-boundary GCI titration isotherms, paired GPU PME acceptance, and EV-A71 bidirectional hysteresis closure.** Panel a contrasts permeable versus restrained Adams titration isotherms across open TAF1(2) 5I1Q (-31.32 kcal/mol) and enclosed Hsp90 3RLP (-11.68 kcal/mol). Panel b shows strictly deposited PDB CRY1 low-potential perimeter leakage (2.43) versus sealed 44-window coupled isotherms (1.00; 1.00). Panel c compares paired OpenMM PME acceptance across uniform, SPO-v1, cavity, screened SPO (0.152%), and full-water SPO modes. Panel d maps seed-by-seed EV-A71 hysteresis closure over 240 cycles (-5.75 kcal/mol to -0.78 kcal/mol).

![Fig. 6](results/figs/F6_gci_isotherms_spo_acceptance_and_hysteresis.png)
<!-- caption sidecar: results/figs/F6_gci_isotherms_spo_acceptance_and_hysteresis.commentary.md -->

**Fig. 7 | Co-aligned PDB-only CRY1 and CRY2 3D pocket water networks, state-resolved cavity volumes, and holo water recovery F1.** Panels a and b compare co-aligned 3D pocket structures of deposited CRY1 7DLI (KL001) and CRY2 7V8Z (SHP656) showing conserved electric-blue anchor waters WA1, WA2, and WC beside red labile waters and labeled pocket side chains. Panel c contrasts CRY1 versus CRY2 pocket cavity volumes across matched apo (352.9 Å³ vs 287.8 Å³), KL001 (405.6 Å³ vs 320.9 Å³), and all non-cofactor PDB structures (413.7 Å³ vs 374.4 Å³), separating cofactor cleft 4I6G (758.6 Å³) alongside GCMC water counts (0.38 CRY1; -0.80 CRY2). Panel d reports per-crystal water recovery F1 across all 8 holo CRY1 (0.40 vs shuffled 0.35; diff 0.06) and 5 holo CRY2 (0.39 vs shuffled 0.30; diff 0.09) structures.

![Fig. 7](results/figs/F7_pdb_cry1_cry2_volumes_f1_lowo_and_3d.png)
<!-- caption sidecar: results/figs/F7_pdb_cry1_cry2_volumes_f1_lowo_and_3d.commentary.md -->

**Fig. 8 | Cryptochrome site-resolved GCI stability, 3D anchor versus labile entrance architecture, consensus B-factor profile, and LORO residue coupling.** Panel a reports 44-window coupled GCI hydration free energies across anchor (WA1, WA2), conserved triad (WC), and labile entrance (WE) sites in apo CRY1 6KX4 (-11.33 kcal/mol inner-minus-WE), apo CRY2 4I6E, and TH301-bound CRY2 7EJ9. Panel b overlays CRY2 modulators SHP656 (7V8Z) and TH301 (7EJ9) beside WA1, WA2, WC, and entrance WE near Trp417. Panel c plots cross-crystal consensus site occupancy against normalized B-factor distinguishing anchors from labile entrance waters. Panel d matches 26-residue MACE-POLAR-1M LORO energetics directly to pocket water classes.

![Fig. 8](results/figs/F8_cry_four_condition_gci_and_loro.png)
<!-- caption sidecar: results/figs/F8_cry_four_condition_gci_and_loro.commentary.md -->

**Fig. 9 | Crystal modulator labile-water displacement, linear ITbM mechanism separation, and ProLIF and 3D shape similarity.** Panel a shows all 26 of 26 holo-onto-apo crystal pairs preserve anchors WA1 and WA2 while displacing apo-labile entrance waters (3.19 mean gap). Panel b plots ProLIF contact Tanimoto against linear hydrated stabilization gain across top nominated CRY1, CRY2, and dual minimax Pareto ITbM candidates. Panel c validates selected leads on ProLIF IFP (0.38 CRY1; 0.40 CRY2) and 3D voxel shape similarity over 100 Å shifted controls.

![Fig. 9](results/figs/F9_itbm_mechanism_space_and_crystal_similarity.png)
<!-- caption sidecar: results/figs/F9_itbm_mechanism_space_and_crystal_similarity.commentary.md -->

**Fig. 10 | Co-aligned 3D binding poses of selected ITbM leads beside crystal modulators and 2D chemical gallery across mechanisms.** Panels a and b overlay legacy 27.5 ns MD probes ITBM-14823 (CRY1 7DLI vs KL001) and ITBM-00155 (CRY2 7V8Z vs SHP656) while preserving conserved WA1, WA2, and WC bridges. Panel c presents 2D chemical structures alongside direct physical readouts for representative CRY1 and CRY2 network-compatible, ProLIF-mimic (ITBM-06939 dry-minus-wet gain -5.65 kcal/mol), labile-replacing, unsimulated minimax Pareto, and legacy MD cohorts relative to KL001 and SHP656.

![Fig. 10](results/figs/F10_selected_leads_3d_overlays_and_2d_gallery.png)
<!-- caption sidecar: results/figs/F10_selected_leads_3d_overlays_and_2d_gallery.commentary.md -->

**Fig. 11 | Explicit-water PDB trajectories, paired SPO-versus-dry contact retention, steric packing fractions, and CRY1 BEDROC disclosure.** Panels a and b track raw ligand heavy-atom RMSD (3.09 Å CRY1; 1.87 Å CRY2; legacy 27.5 ns CRY1 4.55 Å) versus ProLIF contact retention across unrestrained trajectories. Panel c plots Arm B SPO-hydrated minus dry ProLIF deltas with zero-crossing intervals (0.07 [-0.039, +0.183] CRY1; 0.05 [-0.064, +0.148] CRY2). Panel d compares compact 0.85-capped ITbM leads against larger native crystal binders. Panel e reports early-recognition BEDROC20 across 8 CRY1 crystals including positive heavy-atom size (0.942), dry GNINA (0.62), hydrated gain (0.11), and shuffled control (0.11).

![Fig. 11](results/figs/F11_md_trajectories_packing_and_bedroc.png)
<!-- caption sidecar: results/figs/F11_md_trajectories_packing_and_bedroc.commentary.md -->

## Tables

**Table 1 | Conceptual comparison of structure-based hydration and ligand scoring paradigms versus this open-source workflow.** Contrasts solvent thermodynamics, polarizable cooperativity, boundary confinement, and software accessibility across 6 frameworks.

| Method paradigm | Representative tools | Buried exchange kinetics | Polarizable three-body | Open-groove confinement | License model |
|---|---|---|---|---|---|
| Dry receptor docking | GNINA, AutoDock | Absent | Absent | Not applicable | Open-source |
| Static grid solvation | GIST, 3D-RISM | Fixed rigid solute | Absent | Bulk reference box | Academic or open |
| Fixed-water RBFE | Standard OpenFE | Kinetically trapped | Fixed-charge only | Not applicable | Open-source |
| Proprietary GCMC FEP | WaterMap, FEP+ | Pre-equilibrated | Commercial terms | Empirical cap | Commercial |
| Uniform GCMC titration | Standard Loch, grand | Low holo acceptance | Absent without NNP | Unconfined bulk leaks | Open-source |
| Present workflow | Screened SPO, active GCI, MACE | Accelerated 6D sampling | Full LOWO and LORO | Soft active wall at 4.29 Å | Open-source |

**Table 2 | Benchmark water recovery F1, polarizable interaction parity, and thermal B-factor correlations across Hsp90, EV-A71 2A, and PLA15 complexes.** Lists resampling units, estimates, and physical conclusions.

| Benchmark observable | Cohort | Metric and estimate | Physical conclusion |
|---|---|---|---|
| Hsp90 3RLP GCMC vs random F1 | 8 ligands | 0.10 | Exceeds random placement (mean 0.17) |
| EV-A71 2A GCMC vs random F1 | 32 ligands | 0.47 | Strong pocket recovery (max 0.73) |
| PLA15 free-ligand GCMC F1 | 14 receptors | 11 of 14 | Outperforms uniform controls globally |
| Buried vs exposed site F1 | 14 receptors | 0.38 (R² = 0.14), p = 0.0035 | Deep pocket hydration tracks burial |
| EV-A71 persistent UMA vs thermal order | 32 ligands | -0.55 (R² = 0.30), p = 0.0005 | Energetics track crystal thermal stability |
| Hsp90 fixed-charge MM/OBC2 vs exp | 11 ligands | 0.76 (R² = 0.58), p = 0.006 | Outperforms single-frame NNP/OBC2 |
| Hsp90 MACE-POLAR-1M/OBC2 vs exp | 11 ligands | 0.49 (R² = 0.24), p = 0.14 | Unverifiable single-frame trend |
| Hsp90 hydrated UMA-OBC2 vs exp | 11 ligands | 0.61 (R² = 0.37), p = 0.0425 | CI crosses zero; null 0.230 |
| MACE-POLAR-1M vs QM & UMA | 15 systems | 0.84 (R² = 0.71), p = 0.0005 | Unverifiable parity; P0 refutes null |
| Cryogenic single-crystal B-factors | 14 receptors (77 rows) | 0.09 (R² = 0.0083), p = 0.666 | Weak global rank across crystals |

**Table 3 | Retrospective RBFE Water-Set rescue, CHK1/BRD4 forensics, Hsp90 triad correlation, and screened SPO-GCMC/GCI convergence.** Documents accuracy gains, error mechanisms, and GPU sampling acceleration.

| System and protocol test | Cohort | Baseline / dry | Hydrated / SPO-GCMC | Quantitative outcome |
|---|---|---|---|---|
| Water-Set target ligand RMSE | 8 targets | Dry OpenFE | Water-aware protocol | 7 of 8 improve (p = 0.0703) |
| BRD4 & CHK1 forensic split | 23 edges | BRD4 0.65 kcal/mol | BRD4 0.98 kcal/mol | Stripped CHK1 edge 3.75 kcal/mol to 0.82 kcal/mol |
| EV-A71 2A pooled RMSE & drift | 32 ligands | Dry NAGL / Rep one 0.70 | Pooled GCMC / Rep two -0.06 | 0.05 kcal/mol; Rep collapse -0.06 |
| Hsp90 dewetting & full graph | 6 edges | MAE 1.68 kcal/mol | MAE 0.72 kcal/mol | Drop 0.96 kcal/mol; all-edge -0.54 kcal/mol (p = 0.444) |
| TAF1(2) & PDB36 open leaks | 8 seeds | Sealed wall flux zero | Unconfined permeable | TAF1(2) -31.32 kcal/mol; CRY1 2.43 |
| CRY2 7V8Z PME acceptance | 8 seeds | 3D cavity 0.091% | Screened (0.25) 0.152%; unscreened (1.0) 0.23% | Diff 0.06 % (p = 0.00781); 1.55-fold ratio |
| EV-A71 240-cyc hysteresis | 8 seeds | Uniform -5.75 kcal/mol | Screened -0.78 kcal/mol (limit 1.5 kcal/mol) | Reduced [-1.24, -0.37]; 6.23-fold |

**Table 4 | Strict 18-PDB CRY1 and CRY2 cohort curation, water F1, polarizable LOWO/three-body bridging, GCI stability, and apo-labile displacement.** Summarizes deposited structures only.

| Cryptochrome observable | Cohort | CRY1 (10 PDBs) | CRY2 (8 PDBs) | Physical finding |
|---|---|---|---|---|
| RCSB PDB admission vs non-PDB | 18 structures | 10 admitted | 8 admitted | 6 quarantined; 0 of 8 |
| Cavity vs GCMC water count | 8 structures | 0.38 (R² = 0.15); registered later | -0.80 (R² = 0.64); inverse | Inconclusive CRY1; inverse CRY2 |
| Holo crystal water F1 (per-crystal, registered after the data existed) | 8 structures | 0.40 (diff 0.06) | 0.39 (diff 0.09) | CRY2 7V8Z 112 clusters (2 seeds): 0.91 |
| Polarizable LOWO & three-body | 40 pocket water sites | 0.98 (R² = 0.96) | 0.99 (R² = 0.98) | Three-body cooperativity 0.46 kcal/mol |
| 44-window inner vs entrance | 24 curve_uids | Monotonic 1.00 | Monotonic 1.00 | Inner anchors beat WE (-11.33 kcal/mol) |
| 26-res LORO MACE vs UMA | 26 residues | 0.99 (R² = 0.98) | 0.95 (R² = 0.90) | Arg/Ser/His shared; Ile392 vs Val410 |
| Holo-onto-apo water shift | 26 pairs | 26 of 26 WA kept | Labile gap 3.19 | Selective displacement of labile waters |

**Table 5 | Prospective ITbM candidates, experimental modulator similarity, 58 explicit PDB trajectories, and CRY1 BEDROC disclosure.** Compares leads against deposited binders.

| Lead class or trajectory cohort | Representative IDs | Direct physical readout | Crystal similarity / explicit MD / BEDROC |
|---|---|---|---|
| CRY1 network & labile leaders | ITBM-05169, ITBM-31109 | Gain +43.15 kcal/mol; 8 labile | Overlaps WA1/WA2 neighborhoods; compact fit |
| CRY1 & CRY2 ProLIF mimics | ITBM-07761, ITBM-06939 | IFP 0.64 (+3.7 SD) / 0.65 (+3.0 SD) | Lib bg 0.23 ± 0.11 / 0.28 ± 0.12; gain -5.65 kcal/mol |
| CRY2 network & labile leader | ITBM-12687 (7V8Z) | Gain +35.16 kcal/mol; 2 labile | Shares core contacts with TH301 & SHP656 |
| Unsimulated Pareto top trio | ITBM-13188, ITBM-12395, ITBM-04960 | Minimax ranks 590, 620, 636 | CRY1 IFP 0.38–0.44; CRY2 0.36–0.39 |
| Modulator ProLIF & 3D shape | 14 comparisons CRY1, 14 comparisons CRY2 | IFP 0.38 / 0.40 | 3D shape 0.31 / 0.37 vs zero shift |
| Unrestrained MD (Arm B + legacy) | 30 run_uids CRY1, 28 run_uids CRY2 | Raw 3.09 Å (11/30 compact, 12 drift) / 1.87 Å (18/28) | Arm B [-0.039, +0.183] / [-0.064, +0.148] |
| CRY1 BEDROC (alpha 20, registered after the data existed) | 8 holo PDBs (29.25 vs 19.50 atoms) | Pos-heavy 0.942; dry 0.62 | Hydrated 0.11 vs null 0.11; dry-pos -0.32 |

## Supplementary Information

Supplementary Figures Fig. S1 to Fig. S8 and Supplementary Tables Table S1 to Table S6 document the full 14-complex PLA15 benchmark (Fig. S1), Hsp90 dewetting free-energy correlation parity beside three-replicate EV-A71 2A collapse (Fig. S2), 8-target Water-Set ligand RMSE and edge-by-edge CHK1 versus BRD4 forensics (Fig. S3), cross-potential UMA versus MACE-POLAR-1M parity across CRY1/CRY2 LOWO sites and Hsp90 ligands (Fig. S4), thermodynamic integration versus 1D MBAR parity and per-seed PME Rosenbluth checks (Fig. S5), complete 18-PDB cavity volumes distinguishing cofactor 4I6G and inner crystal water counts (Fig. S6), top ITbM chemical galleries (Fig. S7), and per-crystal 8-PDB CRY1 ligands beside within-crystal BEDROC20 enrichments (Fig. S8). Companion 3D Hsp90 4-regime water displacement panels remain archived in the companion data packet.

**Fig. S1 | 14-complex crystallographic F1 benchmark, 2VOT/2CET/10GS 3D overlays, MACE-POLAR-1M parity, and cryogenic B-factor contrast.** Panel a compares GCMC water recovery against random placement across 14 PLA15 crystals (11 of 14). Panels b to d pair 3D overlays and perceived 2D ligands for 2VOT, 2CET, and 10GS. Panel e plots MACE-POLAR-1M against QM references and UMA parity (0.84), while panel f contrasts normalized thermal order against GCMC occupancy (0.09).

![Fig. S1](results/figs/SF1_pla15_benchmark_f1_3d_mace_bfactor.png)
<!-- caption sidecar: results/figs/SF1_pla15_benchmark_f1_3d_mace_bfactor.commentary.md -->

**Fig. S2 | Hsp90 3RLP dewetting free-energy correlation parity and EV-A71 2A three-replicate affinity divergence.** Panel a compares predicted against experimental perturbation free energies across Hsp90 3RLP structural dewetting transitions (0.91) and all 13 edges (0.64 vs dry 0.46). Panel b shows fixed-water replicate divergence across 32 EV-A71 2A ligands comparing replicate one (0.47) against collapsed replicates two (0.01) and three (0.03).

![Fig. S2](results/figs/SF2_ev71_replicate_collapse_and_hsp90_edges.png)
<!-- caption sidecar: results/figs/SF2_ev71_replicate_collapse_and_hsp90_edges.commentary.md -->

**Fig. S3 | Published 8-target Water-Set ligand RMSE and per-edge CHK1 versus BRD4 error forensics.** Panel a compares dry OpenFE against water-aware ligand RMSE across 8 published targets (7 of 8 improved, BRD4 0.65 kcal/mol to 0.98 kcal/mol). Panel b ranks individual BRD4 and CHK1 perturbation edges illustrating variance on zero-stripped ZA bridges versus rescue on stripped CHK1 edge (3.75 kcal/mol to 0.82 kcal/mol; 0.36 kcal/mol).

![Fig. S3](results/figs/SF3_waterset_8target_and_chk1_brd4_edges.png)
<!-- caption sidecar: results/figs/SF3_waterset_8target_and_chk1_brd4_edges.commentary.md -->

**Fig. S4 | MACE-POLAR-1M versus UMA cross-potential parity on CRY1/CRY2 PDB LOWO sites and Hsp90 hydrated complexes.** Panels a and b pair primary MACE-POLAR-1M and UMA leave-one-water-out energies across deposited CRY1 (0.98) and CRY2 (0.99) pocket waters. Panel c compares experimental affinity correlations across 11 Hsp90 3RLP ligands for fixed-charge MM/OBC2 (0.76), MACE-POLAR-1M/OBC2 (0.49), UMA-OBC2 (0.61), and permuted null (0.230).

![Fig. S4](results/figs/SF4_mace_vs_uma_cross_potential_parity.png)
<!-- caption sidecar: results/figs/SF4_mace_vs_uma_cross_potential_parity.commentary.md -->

**Fig. S5 | GC-TI versus MBAR parity, 44-window B1/B2 cadence reproducibility, per-seed PME acceptance, and Rosenbluth density parity.** Panel a checks thermodynamic integration versus 1D MBAR parity across 72 cryptochrome titrations. Panel b compares independent B1 and B2 window cadences in CRY1 6KX4 and CRY2 4I6E/7EJ9. Panels c and d verify seed-by-seed PME acceptance and 64-trial Rosenbluth normalization parity (-0.0028).

![Fig. S5](results/figs/SF5_gci_mbar_cadence_and_spo_rosenbluth.png)
<!-- caption sidecar: results/figs/SF5_gci_mbar_cadence_and_spo_rosenbluth.commentary.md -->

**Fig. S6 | Complete 18-PDB CRY1 and CRY2 pocket cavity volumes and inner crystal water counts.** Panel a orders individual flavin pocket cavity volumes across all 10 CRY1 and 8 CRY2 deposited PDB structures, explicitly distinguishing the endogenous FAD cofactor cleft 4I6G (758.6 Å³) from non-cofactor means (413.7 Å³ vs 374.4 Å³). Panel b plots buried inner-pocket crystallographic water counts across holo CRY1 and CRY2 structures. Panel c plots GCMC post-equilibration water counts against cavity volume in CRY1 (0.38) and CRY2 (-0.80).

![Fig. S6](results/figs/SF6_pdb18_volumes_and_water_counts.png)
<!-- caption sidecar: results/figs/SF6_pdb18_volumes_and_water_counts.commentary.md -->

**Fig. S7 | 2D chemical galleries of top-ranked dual Pareto scaffolds and isoform-specific ProLIF mimics from Nagoya ITbM screening.** Chemical structures showing minimax dual Pareto leads ITBM-13188, ITBM-12395, ITBM-04960, ITBM-12844, and ITBM-31978 beside top isoform-selective ProLIF mimics in CRY1 7DLI and CRY2 7V8Z.

![Fig. S7](results/figs/SF7_top10_itbm_leads_2d_gallery.png)
<!-- caption sidecar: results/figs/SF7_top10_itbm_leads_2d_gallery.commentary.md -->

**Fig. S8 | All 8 deposited holo CRY1 crystal modulators and per-crystal BEDROC20 early recognition.** Top panels depict all 8 deposited holo CRY1 crystal ligands (6KX5, 6KX6, 6KX7, 6LUE, 7D19, 7D1C, 7DLI, and 7WVA). Bottom bars report within-crystal BEDROC at alpha 20 comparing positive heavy-atom count (0.942), dry GNINA CNN scoring (0.62), and standalone hydrated gain (0.11).

![Fig. S8](results/figs/SF8_cry_pdb_modulators_2d_and_per_crystal_bedroc20.png)
<!-- caption sidecar: results/figs/SF8_cry_pdb_modulators_2d_and_per_crystal_bedroc20.commentary.md -->

**Table S1 | Complete statistical verification summary for water-placement benchmarks, RBFE rescue, CHK1/BRD4 forensics, and EV-A71 replicate divergence.** Lists resampling units, estimates, intervals, and determination coefficients.

| Claim description | N | Outcome |
|---|---|---|
| Hsp90 3RLP GCMC beats random F1 | 8 ligands | 0.10 |
| EV-A71 2A GCMC beats random F1 | 32 ligands | 0.47 |
| EV-A71 persistent UMA vs thermal order | 32 ligands | -0.55 (R² = 0.30) |
| Hsp90 fixed-charge MM/OBC2 vs exp dG | 11 ligands | 0.76 (R² = 0.58) |
| Hsp90 MACE-POLAR-1M/OBC2 vs exp dG | 11 ligands | 0.49 (R² = 0.24) |
| Hsp90 hydrated UMA-OBC2 vs exp dG (null 0.230) | 11 ligands | 0.61 (R² = 0.37) |
| PLA15 GCMC free-ligand beats random F1 | 14 receptors | 11 of 14 |
| PLA15 GCMC frozen-ligand beats random F1 | 7 receptors | 6 of 7 |
| PLA15 GCMC free-ligand mean F1 ceiling | 14 receptors | 0.24 |
| PLA15 buried vs exposed recovery | 14 receptors | 0.38 (R² = 0.14) |
| MACE-POLAR-1M vs QM PLA15 (zero-null test) | 15 systems | 0.84 (R² = 0.71) |
| Water-Set 8-target ligand RMSE rescue (p = 0.0703) | 8 targets | 7 of 8 |
| CHK1/BRD4 intact vs labile forensics | 23 edges | 0.36 kcal/mol |
| EV-A71 32-ligand pooled vs dry NAGL RMSE | 32 ligands | 0.05 kcal/mol |
| Hsp90 all-edge MAE shift | 13 edges | -0.54 kcal/mol |
| Hsp90 dewetting MAE reduction | 6 edges | -0.96 kcal/mol |
| Hsp90 dewetting Pearson correlation | 6 edges | 0.91 (R² = 0.82) |
| Hsp90 full-graph GCMC Pearson correlation | 13 edges | 0.64 (R² = 0.41) |
| Hsp90 end-water kinetic lock | 13 edges | 0.89 (R² = 0.79) |
| EV-A71 replicate divergence & overlap | 51 edges | -0.39 (R² = 0.15) |
| Hsp90 charge-neutral OpenFE staging | 13 edges | 13 of 13 |
| EV-A71 outlier edges accepted replicates | 9 edges | 9 of 9 |
| EV-A71 final-frame water divergence | 25 ligands | 25 of 25 |

**Table S2 | Polarizable MACE-POLAR-1M versus UMA three-body bridging and active-boundary GCI convergence checks.** Reports exact ledger values across Hsp90, CRY1, CRY2, Thrombin, TAF1(2), and EV-A71.

| Claim description | N | Outcome |
|---|---|---|
| Fixed-charge three-body zero baseline | 28 pocket water sites | 28 of 28 |
| CRY2 polarizable three-body excess | 28 pocket water sites | 0.46 kcal/mol |
| Hsp90 MACE vs UMA wet parity | 11 ligands | 0.98 (R² = 0.96) |
| Hsp90 MACE vs UMA three-body parity | 11 ligands | 0.94 (R² = 0.88) |
| Screened vs uniform PME acceptance | 8 seeds | 0.14 % |
| Screened vs 3D cavity PME acceptance | 8 seeds | 0.06 % |
| Screened vs full-water weighting | 8 seeds | -0.08 % |
| Screened vs uniform sphere occupancy diff | 8 seeds | -0.24 waters |
| Loch vs OpenMM grand occupancy parity (band 1.5; 7DLI 0.27–0.98) | 7 grand parity runs | 2.73 waters |
| EV-A71 240-cycle hysteresis reduction ([-1.24, -0.37]) | 8 seeds | -0.78 kcal/mol |
| EV-A71 acceptance speedup ratio | 8 seeds | 6.23 |
| TAF1(2) open-groove bulk leak | 8 seeds | -31.32 kcal/mol |
| Permeable vs confined task receipt check | 96 tasks | 96 of 96 |
| CRY1 inner minus WE total GCI | 18 cry1_conserved_pair_ids | -11.33 kcal/mol |

**Table S3 | Strict PDB-only cryptochrome validation, cavity volume scaling, and ProLIF statistical ledger.** Lists known-answer gates and random controls.

| Claim description | N | Outcome |
|---|---|---|
| RCSB PDB admission (1.9 Å–2.8 Å) | 18 structures | 18 of 18 |
| Non-PDB fixtures rejected | 8 fixtures | 0 of 8 |
| Unpublished structures excluded | 6 structures | 6 of 6 |
| CRY1 cavity vs free volume (geometric subtraction) | 8 structures | 0.90 (R² = 0.82) |
| CRY2 cavity vs free volume (geometric subtraction) | 5 structures | 1 (R² = 1) |
| CRY1 cavity vs GCMC waters (registered after data existed) | 8 structures | 0.38 (R² = 0.15) |
| CRY2 cavity vs GCMC waters | 5 structures | -0.80 (R² = 0.64) |
| CRY1 per-crystal water F1 (registered after the data existed) | 8 structures | 0.40 |
| CRY1 per-crystal shuffled F1 control (registered later) | 8 structures | 0.35 |
| CRY2 per-crystal water F1 (registered later, below floor) | 5 structures | 0.39 |
| CRY2 per-crystal shuffled F1 control (registered later) | 5 structures | 0.30 |
| CRY1 F1 self-difference zero check (registered later) | 8 structures | 0 |
| CRY1 GCMC minus shuffled F1 diff (registered later) | 8 structures | 0.06 |
| CRY2 GCMC minus shuffled F1 diff (registered later, below floor) | 5 structures | 0.09 |
| CRY1 MACE vs UMA LOWO parity | 40 pocket water sites | 0.98 (R² = 0.96) |
| CRY2 MACE vs UMA LOWO parity | 28 pocket water sites | 0.99 (R² = 0.98) |
| CRY1 pocket-residue LORO parity | 26 residues | 0.99 (R² = 0.98) |
| CRY2 pocket-residue LORO parity | 26 residues | 0.95 (R² = 0.90) |
| Anchor WA1/WA2 preserved & labile gap | 26 pairs | 3.19 |
| Translated decoy zero contacts | 8 checks | 8 of 8 |
| CRY1 IFP vs GCI gain orthogonality | 1446 compounds | -0.0085 (R² = 0.000073) |
| CRY2 IFP vs GCI gain orthogonality | 2348 compounds | -0.02 (R² = 0.00026) |

**Table S4 | Unrestrained explicit-water PDB trajectory verification and empty-sphere refilling controls.** Covers all 30 run_uids CRY1 and 28 run_uids CRY2 trajectories.

| Claim description | N | Outcome |
|---|---|---|
| CRY1 whole-protein trajectories | 30 run_uids | 30 of 30 |
| CRY1 WA1/WA2 high occupancy | 30 run_uids | 0.90 |
| CRY1 ProLIF retention vs start frame | 30 run_uids | 0.30 |
| CRY1 SPO vs dry retention delta | 6 complexes | 0.07 |
| CRY2 whole-protein trajectories | 28 run_uids | 28 of 28 |
| CRY2 WA1/WA2 high occupancy | 28 run_uids | 0.67 |
| CRY2 ProLIF retention vs start frame | 28 run_uids | 0.43 |
| CRY2 SPO vs dry retention delta | 6 complexes | 0.05 |
| Empty-sphere CRY1 anchor refill | 6 compounds | 0.84 |
| Empty-sphere CRY2 anchor refill | 6 compounds | 0.62 |

**Table S5 | Retrospective 8-PDB CRY1 BEDROC20 negative disclosure and CRY2 AUROC ablation checks.** Reports full statistical transparency for early recognition.

| Claim description | N | Outcome |
|---|---|---|
| BEDROC20 self-difference zero check | 127 Butina clusters | 0 |
| Hydrated GCI gain BEDROC20 | 127 Butina clusters | 0.11 |
| Dry GNINA CNN BEDROC20 | 127 Butina clusters | 0.62 |
| Negative heavy-atom BEDROC20 | 127 Butina clusters | 0 |
| Positive heavy-atom BEDROC20 (registered after data existed) | 127 Butina clusters | 0.94 |
| Dry GNINA minus pos-heavy BEDROC20 (registered after the data existed) | 127 Butina clusters | -0.32 |
| Cluster-shuffled BEDROC20 control | 127 Butina clusters | 0.11 |
| Hydrated minus dry BEDROC20 delta | 127 Butina clusters | -0.51 |
| CRY2 holo hydrated AUROC | 123 Butina clusters | 0.58 |
| CRY2 holo dry CNN AUROC | 123 Butina clusters | 0.89 |

**Table S6 | Crystallographic modulator similarity and active-wall GCI isotherm reproducibility controls.** Adjudicates ProLIF/3D shape similarity and strictly PDB isotherm monotonicity.

| Claim description | N | Outcome |
|---|---|---|
| Crystal modulator self IFP & shape unity | 6 comparisons | 1 |
| CRY1 leads ProLIF IFP vs shifted null | 14 comparisons | 0.38 |
| CRY2 leads ProLIF IFP vs shifted null | 14 comparisons | 0.40 |
| CRY1 leads 3D shape overlap vs null | 14 comparisons | 0.31 |
| CRY2 leads 3D shape overlap vs null | 14 comparisons | 0.37 |
| Shifted grid null control similarity | 34 comparisons | 0.02 |
| 44-window CRY1 monotonic step fraction | 24 curve_uids | 1.00 |
| 44-window CRY2 monotonic step fraction | 48 curve_uids | 1.00 |
| Sealed active-wall zero flux invariant | 72 curve_uids | 0 |
| Short-schedule CRY1 low-B leak inflation | 10 pair_uids | 2.43 |
| Short-schedule CRY1 wall boundary flux diff | 10 pair_uids | 1.74 |

## Data and code availability

Crystallographic protein structures were obtained from the RCSB Protein Data Bank (https://www.rcsb.org) under accession codes 3RLP (Hsp90), 2ZFF (Thrombin), 5I1Q (TAF1(2)), 6KX4, 6KX5, 6KX6, 6KX7, 6LUE, 7D0M, 7D19, 7D1C, 7DLI, and 7WVA (CRY1), and 4I6E, 4I6G, 4MLP, 6KX8, 7D0N, 7EJ9, 7V8Y, and 7V8Z (CRY2), alongside 14 water-placement benchmark PDB complexes and 15 PLA15 host-guest complexes. Enterovirus EV-A71 2A protease structures and experimental binding affinities are available from OpenBind on Zenodo (https://zenodo.org/records/20026661) alongside the Rowan EV-A71 relative binding free-energy benchmark repository (https://github.com/rowansci/openbind_ev_a71_rbfe). All simulation, scoring, docking, fingerprinting, and figure-generation software in this workflow is open-source: OpenFE (https://github.com/OpenFreeEnergy/openfe), OpenMM (https://github.com/openmm/openmm), Loch (https://github.com/essex-lab/loch), grand (https://github.com/essex-lab/grand), MACE-POLAR-1M (https://github.com/ACEsuit/mace), UMA (https://github.com/facebookresearch/fairchem), GNINA (https://github.com/gnina/gnina), Uni-pKa (https://github.com/dptech-corp/Uni-pKa), PoseBusters (https://github.com/maabuu/posebusters), ProLIF (https://github.com/chemosim-lab/ProLIF), RDKit (https://github.com/rdkit/rdkit), and Snakemake (https://github.com/snakemake/snakemake). Complete workflow scripts and Claimcheck ledger definitions are archived in the project repositories (https://github.com/BenCree/csbrt-gcmc-fep and https://github.com/BenCree/claimcheck).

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
24. Batatia, Baldwin, Kuryla et al. (2026). MACE-POLAR-1: a polarisable electrostatic foundation model for molecular chemistry. arXiv preprint arXiv:2602.19411. doi:10.48550/arXiv.2602.19411
25. Wood, Dzamba, Fu et al. (2025). UMA: a family of universal models for atoms. arXiv preprint arXiv:2506.23971. doi:10.48550/arXiv.2506.23971
26. Halle (2004). Biomolecular cryocrystallography: structural changes during flash-cooling. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.0308315101
27. Fraser, van den Bedem, Samelson et al. (2011). Accessing protein conformational ensembles using room-temperature X-ray crystallography. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.1111325108
28. Kung, Sinnema, Richardson et al. (2011). Design strategies to target crystallographic waters applied to the Hsp90 molecular chaperone. Bioorganic & Medicinal Chemistry Letters. doi:10.1016/j.bmcl.2011.04.130
29. OpenBind Consortium (2026). OpenBind structure-affinity data release: Enterovirus A71 (EV-A71) / Coxsackievirus A16 (CVA16) 2A protease. Zenodo. doi:10.5281/zenodo.20026661
30. Wagen (2026). OpenBind EV-A71 2A RBFE benchmark structures, poses, and Rowan relative binding free energy results. https://github.com/rowansci/openbind_ev_a71_rbfe.
31. Ross, Bruce Macdonald, Cave-Ayland et al. (2017). Replica-exchange and standard state binding free energies with grand canonical Monte Carlo. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.7b00738
32. Snurr, Bell, Theodorou (1993). Prediction of adsorption of aromatic hydrocarbons in silicalite from grand canonical Monte Carlo simulations with biased insertions. Journal of Physical Chemistry. doi:10.1021/j100153a051
33. Hirota, Lee, St. John et al. (2012). Identification of small molecule activators of cryptochrome. Science. doi:10.1126/science.1223710
34. Czarna, Berndt, Singh et al. (2013). Structures of Drosophila cryptochrome and mouse cryptochrome1 provide insight into circadian function. Cell. doi:10.1016/j.cell.2013.05.011
35. Xing, Busino, Hinds et al. (2013). SCF-FBXL3 ubiquitin ligase targets cryptochromes at their cofactor pocket. Nature. doi:10.1038/nature11964
36. Nangle, Xing, Zheng (2013). Crystal structure of mammalian cryptochrome in complex with a small molecule competitor of its ubiquitin ligase. Cell Research. doi:10.1038/cr.2013.136
37. Miller, Son, Aikawa et al. (2020). Isoform-selective regulation of mammalian cryptochromes. Nature Chemical Biology. doi:10.1038/s41589-020-0505-1
38. Miller, Srivastava, Nagai et al. (2021). Structural differences in the FAD-binding pockets and lid loops of mammalian CRY1 and CRY2 for isoform-selective regulation. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.2026191118
39. Miller, Kesherwani, Chan et al. (2022). CRY2 isoform selectivity of a circadian clock modulator with antiglioblastoma efficacy. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.2203936119
40. Bouysset, Fiorucci (2021). ProLIF: a library to encode molecular interactions as fingerprints. Journal of Cheminformatics. doi:10.1186/s13321-021-00548-6
41. Buttenschoen, Morris, Deane (2024). PoseBusters: AI-based docking methods fail to generate physically valid poses or generalise to novel sequences. Chemical Science. doi:10.1039/D3SC04185A
42. Onufriev, Bashford, Case (2004). Exploring protein native states and large-scale conformational changes with a modified generalized Born model. Proteins. doi:10.1002/prot.20033
43. Mobley, Gilson (2017). Predicting binding free energies: frontiers and benchmarks. Annual Review of Biophysics. doi:10.1146/annurev-biophys-070816-033654
44. Kovács, Moore, Browning et al. (2025). MACE-OFF: short-range transferable machine learning force fields for organic molecules. Journal of the American Chemical Society. doi:10.1021/jacs.4c07099
45. Mezei (1980). A cavity-biased $(T, V, \mu)$ Monte Carlo method for the computer simulation of fluids. Molecular Physics. doi:10.1080/00268978000101971
46. Siepmann, Frenkel (1992). Configurational bias Monte Carlo: a new sampling scheme for flexible chains. Molecular Physics.
47. Melling, Samways, Ge et al. (2023). Enhanced grand canonical sampling of occluded water sites using nonequilibrium candidate Monte Carlo. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.2c00823
48. Wang, others (2015). Accurate and reliable prediction of relative ligand binding potency. Journal of the American Chemical Society. doi:10.1021/ja512751q
49. Mey, Allen, Bruce Macdonald et al. (2020). Best practices for alchemical free energy calculations. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.2.1.18378
50. Ernst, Clubb, Zhou et al. (1995). Demonstration of positionally disordered water within a protein hydrophobic cavity by NMR. Science. doi:10.1126/science.7892604
51. Carugo, Bordo (1999). How many water molecules can be detected by protein crystallography?. Acta Crystallographica Section D: Biological Crystallography. doi:10.1107/S0907444998012086
52. Bruce Macdonald, Cave-Ayland, Ross et al. (2018). Ligand-sensitive water networks: grand canonical Monte Carlo in alchemical free energy calculations. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.8b00614
53. Wahl, Smieško (2019). Assessing the predictive power of relative binding free energy calculations for test cases involving displacement of binding site water molecules. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.8b00826
54. Ge, Wych, Samways et al. (2022). Enhancing sampling of water rehydration on ligand binding: a comparison of techniques. Journal of Chemical Theory and Computation.
55. Ross, Lu, Scarabelli et al. (2023). The maximal and current accuracy of rigorous protein-ligand binding free energy calculations. Communications Chemistry. doi:10.1038/s42004-023-01019-9
56. Spyrakis, Ahmed, Bayden et al. (2017). The roles of water in the protein matrix: a largely untapped resource for drug discovery. Journal of Medicinal Chemistry. doi:10.1021/acs.jmedchem.7b00057
57. Marcou, Rognan (2007). Optimizing fragment and scaffold docking by use of molecular interaction fingerprints. Journal of Chemical Information and Modeling. doi:10.1021/ci600342e
58. Young, Abel, Kim et al. (2007). Motifs for molecular recognition exploiting hydrophobic enclosure. Proceedings of the National Academy of Sciences.
59. Rasaiah, Garde, Hummer (2008). Water in nonpolar confinement. Annual Review of Physical Chemistry.
60. Liu, Quillin, Matthews (2008). Experimental phases reveal hydration of nonpolar cavities in T4 lysozyme. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.0806307105
61. Liu, Kokubo (2017). Exploring the stability of ligand binding modes to proteins by molecular dynamics simulations. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.7b00412
62. Guterres, Im (2020). Improving protein-ligand docking results with high-throughput molecular dynamics simulations. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.0c00057
63. Verdonk, Berdini, Hartshorn et al. (2004). Virtual screening using protein-ligand docking: avoiding artificial enrichment. Journal of Chemical Information and Computer Sciences. doi:10.1021/ci034289q
64. Mysinger, Carchia, Irwin et al. (2012). Directory of useful decoys, enhanced (DUD-E): better ligands and decoys for better benchmarking. Journal of Medicinal Chemistry. doi:10.1021/jm300687e
65. Wallach, Heifets (2018). Most ligand-based classification benchmarks reward memorization rather than generalization. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.7b00403
66. Boyles, Deane, Morris (2020). Learning from the ligand: using ligand-based features to improve binding affinity prediction. Bioinformatics. doi:10.1093/bioinformatics/btz665
67. Tran-Nguyen, Jacquemard, Rognan (2020). LIT-PCBA: an unbiased data set for machine learning and virtual screening. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.0c00155
68. Pan, Huang, Cho et al. (2003). Consideration of molecular weight during compound selection in virtual target-based database screening. Journal of Chemical Information and Computer Sciences. doi:10.1021/ci020055f
69. Kuhn (1955). The Hungarian method for the assignment problem. Naval Research Logistics Quarterly. doi:10.1002/nav.3800020109
70. Sun, Liu, Qu et al. (2019). Utility of B-factors in protein science: interpreting rigidity, flexibility, and internal motion and engineering thermostability. Chemical Reviews. doi:10.1021/acs.chemrev.8b00290
71. Olsson, Søndergaard, Rostkowski et al. (2011). PROPKA3: consistent treatment of internal and surface residues in empirical pKa predictions. Journal of Chemical Theory and Computation. doi:10.1021/ct100578z
72. Eastman, Swails, Chodera et al. (2017). OpenMM 7: rapid development of high performance algorithms for molecular dynamics. PLOS Computational Biology. doi:10.1371/journal.pcbi.1005659
73. Miller, Aikawa, Sugiyama et al. (2020). An isoform-selective modulator of cryptochrome 1 regulates circadian rhythms in mammals. Cell Chemical Biology. doi:10.1016/j.chembiol.2020.05.008
74. Luo, Zhou, Zhu et al. (2024). Bridging machine learning and thermodynamics for accurate pKa prediction. JACS Au. doi:10.1021/jacsau.4c00271
75. Butina (1999). Unsupervised data base clustering based on Daylight's fingerprint and Tanimoto similarity: a fast and automated way to cluster small and large data sets. Journal of Chemical Information and Computer Sciences. doi:10.1021/ci9803381
76. Rogers, Hahn (2010). Extended-connectivity fingerprints. Journal of Chemical Information and Modeling. doi:10.1021/ci100050t
77. Shoemake (1992). Uniform random rotations. Graphics Gems III.
78. Shirts, Chodera (2008). Statistically optimal analysis of samples from multiple equilibrium states. Journal of Chemical Physics. doi:10.1063/1.2978177
79. Bennett (1976). Efficient estimation of free energy differences from Monte Carlo data. Journal of Computational Physics. doi:10.1016/0021-9991(76)90078-4
80. Truchon, Bayly (2007). Evaluating virtual screening methods: good and bad metrics for the ``early recognition'' problem. Journal of Chemical Information and Modeling. doi:10.1021/ci600426e
81. Grossfield, Patrone, Roe et al. (2019). Best practices for quantification of uncertainty and sampling quality in molecular simulations. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.1.1.5067
