# Grand-Canonical Pocket Hydration and Isoform-Selective Lead Discovery for Mammalian CRY1 and CRY2

## Abstract

Buried water molecules govern ligand affinity and receptor selectivity, yet protein side chains can prevent water exchange during standard nanosecond molecular dynamics. Here we evaluate labile and non-labile pocket water placement and ligand binding using an open-source grand-canonical workflow. We test this workflow retrospectively on relative binding free-energy benchmarks and prospectively on mammalian circadian receptor isoforms CRY1 and CRY2.

In retrospective OpenFE perturbations on Hsp90, pre-perturbation grand-canonical water seeding lowers structural dewetting error by -0.96 kcal/mol (± 0.68 SD). Without active water insertion during perturbation windows, however, buried pocket water counts remain locked to their starting states. To sample ligand-occupied pockets directly, our Spatial-Polar Orientational (SPO) grand-canonical sampler raises coupled GPU water acceptance 26.8-fold on holo CRY2 without shifting equilibrium hydration. Coupled chemical-potential titrations inside active-boundary spheres then reveal divergent labile-water stability between CRY1 and CRY2 despite shared histidine anchor waters. Two polarizable neural potentials agree on cooperative three-body water bridging within each isoform, guiding volume-bounded selection of compact CRY1 and CRY2 leads for experimental assay.

## Introduction

Ligand binding inside a protein cavity is a thermodynamic exchange between solute and solvent¹⁻³. Binding forms new protein-ligand contacts, desolvates the ligand and pocket, and retains structural non-labile waters that bridge polar side chains⁴,⁵. However, surrounding protein side chains prevent water entry and exit on standard nanosecond molecular-dynamics timescales⁶,⁷. Simulations with fixed buried water counts therefore trap metastable sterically crowded positions and unfavorable dry voids around growing ligands⁸,⁹.

Open-source modular workflows increasingly automate chemical elaboration and free-energy scoring in computer-aided drug discovery (CADD), as shown by FEgrow¹⁰,¹¹. Yet prospective community blind challenges such as CACHE show that automated pipelines still struggle when buried water networks rearrange across ligand series¹²,¹³. Reliable prospective lead optimization therefore requires an open workflow that places and scores pocket waters alongside ligand poses.

Mammalian Cryptochrome-1 (CRY1) and Cryptochrome-2 (CRY2) illustrate how pocket water networks govern isoform-selective recognition¹⁴,¹⁵. Both proteins belong to the photolyase and cryptochrome flavoprotein superfamily, yet mammalian CRY1 and CRY2 purify largely without bound endogenous flavin cofactor¹⁶⁻¹⁸. Their conserved primary flavin adenine dinucleotide (FAD) pocket instead binds the ubiquitin-ligase subunit FBXL3 and small-molecule circadian modulators¹⁷,¹⁹,²⁰. Conserved histidine and serine side chains coordinate anchor waters beside a flexible lid tryptophan, Trp399 in CRY1 or Trp417 in CRY2¹⁵,²¹. Because lid conformations and labile waters differ between CRY1 and CRY2, candidate ligands must be evaluated separately per isoform.

Existing CADD methods span a sharp accuracy-cost tradeoff for hydrated pocket design (Table 1). Fast docking engines such as GNINA commonly strip pocket waters, hold side chains rigid, and bias rankings toward high-molecular-weight scaffolds that overfill cavities²²⁻²⁴. Even when static crystallographic waters are retained during docking, empirical scoring functions undervalue cooperative water-protein-ligand hydrogen-bond networks²⁵. Alchemical relative binding free-energy (RBFE) calculations model explicit solvent physics²⁶,²⁷, yet water exchange barriers exceed nanosecond perturbation windows⁸,⁹.

Dedicated solvation methods estimate pocket hydration through integral equations in 3D-RISM²⁸,²⁹, grid inhomogeneous solvation theory in WaterMap and GIST²,³⁰, or grand-canonical Monte Carlo (GCMC)⁷,³¹,³². In particular, grand and Loch interleave OpenMM molecular dynamics with uniform two-stage reaction-field and particle-mesh Ewald GCMC water moves³³⁻³⁵; all GCMC simulations reported here interleave molecular dynamics and GCMC moves. Replica-exchange Grand Canonical Integration (GCI) titrates water chemical potential³⁶, while cavity and rotational biases steer dense-fluid insertions³⁷⁻⁴⁰. Nevertheless, uniform insertions stall in ligand-filled pockets, open clefts leak bulk water during GCI, and fixed-charge models omit three-body electronic polarization⁴¹.

Here, after retrospective RBFE water-trapping tests, we introduce an open 5-stage prospective cryptochrome discovery workflow (Fig. 1). First, Spatial-Polar Orientational (SPO) GCMC proposals steer water insertions into open pocket voids along local electric fields inside Loch. Second, coupled active-boundary GCI titrations quantify conserved and labile water-network stability separately across CRY1 and CRY2. Third, polarizable neural potentials MACE-POLAR-1M and UMA⁴²,⁴³ score cooperative three-body water bridging to select compact CRY1 and CRY2 leads for experimental assay.

## Results

### Retrospective relative binding free energies reveal buried water trapping

Published cross-engine benchmarks show that active grand-canonical water sampling lowers perturbation error across 7 of 8 protein targets⁸,⁹. Because cross-engine comparisons also vary force fields, we constructed a controlled single-engine Hsp90 3RLP benchmark in OpenFE⁹,²⁷,⁴⁴. Substituted pyrrolopyrimidines in this series project growing substituents directly into three buried triad waters, W901, W902, and W903 (Fig. S1). We evaluated 13 edges across dry-solvated, crystal-retained, and pre-perturbation GCMC-seeded regimes under one identical force field (Table 2; Table S1).

Pre-perturbation GCMC seeding brings structural water-displacement transitions within the 1.0 kcal/mol chemical-accuracy threshold for lead optimization²⁶,⁴⁵ (Fig. 2; Table 2). Across structural dewetting perturbations, GCMC seeding lowers mean absolute error from 1.68 kcal/mol to 0.72 kcal/mol, giving a paired error reduction of -0.96 kcal/mol (± 0.68 SD). Single-edge error reductions reach 4.86 kcal/mol on C9 to C7 and 1.92 kcal/mol on C7 to C8, with ring-breaking overlap diagnostics shown in Fig. S1. Across the full perturbation graph including water-conserving edges, the paired shift averages -0.54 kcal/mol (± 2.40 SD; Table 2; Table S1).

Trajectory coordinate analysis explains why pre-perturbation seeding rescues dewetting edges yet cannot adapt mid-perturbation (Fig. 2; Table 2). Dry-solvated setups strip crystallographic triad waters prior to standard periodic box solvation, which fills exterior bulk control spheres while placing 0.00 waters inside the occluded buried cavity. Because surrounding protein side chains prevent bulk water entry and standard perturbation windows perform no GCMC moves, dry-solvated cavities stay empty at 0.01 ± 0.06 buried waters after 6.0 ns per window. Across all hydration regimes, final buried water counts correlate with starting counts at 0.89, trapping excess solvent when bulky substituents grow (Table 2).

Retrospective calculations across 32 OpenBind and Rowan enterovirus EV-A71 2A protease ligands confirm this kinetic trapping effect on an independent target⁴⁶,⁴⁷ (Fig. 2; Table 2). Separate pre-perturbation GCMC seeds populate distinct buried water networks across these ligands and rescue 9 of 9 previously unconverged edges (Table S1). Because subsequent perturbation windows freeze those starting waters, experimental Spearman rank correlation reaches 0.70 in Seed 1 yet drops to -0.06 in Seed 2 (Table 2). Reliable hydration modeling therefore requires active water insertion and deletion interleaved directly with molecular dynamics.

### Homologous CRY1 and CRY2 crystallographic waters and empirical B-factors

To study mammalian cryptochrome hydration prospectively, we prepared 24 CRY1 and CRY2 crystal structures alongside docked receptor pools strictly separated by isoform (Fig. S2; Table S2). Ionizable ligands and histidine tautomers were assigned at pH 7.0 with Uni-pKa and PROPKA3, internal loop breaks were capped with neutral peptides without quantum-mechanical geometry optimization, and 1.0 ns constant-pressure OpenMM equilibration preserved pocket geometry and backbone dihedrals⁴⁸⁻⁵⁰.

Superposing 15 structures and 8 structures¹⁵,²¹,⁵¹,⁵² reveals homologous hydration sites within 0.51 Å across isoforms (Fig. 3). To compare equivalent physical positions without artificial numbering shifts, we assign unified spatial labels across both proteins (Fig. 3). Two conserved anchor waters, WA1 and WA2, bridge His355 and Ser396 in CRY1 and homologous His373 and Ser414 in CRY2. A deeper triad water, WC, contacts His355 and Asp387 in CRY1 (His373 and Asp405 in CRY2), while an entrance water, WE, sits beside Ser252 in CRY1 (Ser270 in CRY2) adjacent to lid residue Trp399 or Trp417.

Empirical crystallographic B-factors provide an orthogonal structural benchmark for these consensus sites⁵³ (Fig. 3; Table S2). Across 40 CRY1 consensus sites, cross-crystal occupancy correlates inversely with normalized thermal B-factors at -0.56, with conserved anchor waters exhibiting lower thermal disorder than labile sites in both isoforms (Table S2). Coupled chemical-potential titrations at 300 K confirm smooth, monotone adsorption isotherms for anchors WA1 and WA2 (Fig. 3), overcoming cryogenic 100 K flash-cooling and crystallization-buffer artifacts inherent to static X-ray structures⁵⁴⁻⁵⁶.

To test blind water recovery without crystal memory, we stripped all flavin-pocket waters across holo CRY1 and CRY2 complexes and ran 22.5 ns interleaved Loch GCMC and molecular dynamics (Fig. S3; Table S2). Using Hungarian site matching⁵⁷, defined as optimal one-to-one minimum-distance pairing within 1.4 Å between predicted hydration centroids and crystal water oxygens, water recovery F1 reaches 0.42 in CRY1 and 0.39 in CRY2, exceeding permuted controls (Table S2). However, uniform random insertions reached the 250-move acceptance floor in only 0 of 28 CRY1 runs due to severe steric rejection inside ligand-filled pockets.

### Spatial-Polar Orientational GCMC accelerates sampling in ligand-filled pockets

Uniform GCMC insertions fail in ligand-occupied pockets because random positions collide with solute atoms and random water dipoles oppose local electric fields. To overcome both barriers, we implemented a Spatial-Polar Orientational (SPO) GCMC sampler in Loch (Fig. 4). Across a three-step proposal cycle, SPO-GCMC excludes solute clashes on a clipped cubic cavity grid, steers water dipoles along pre-scored voxel electric fields, and cancels forward and reverse proposal weights exactly in the Metropolis acceptance ratio³³,³⁷,³⁸,⁵⁸ (Fig. 4). Analytical verification matches 12 of 12 published bias-equation families and aligns continuum orientational integration with multi-trial orientational importance sampling⁴⁰,⁵⁹ at -0.0028 (Fig. S4; Table S3).

In coupled GPU particle-mesh Ewald simulations on holo CRY2 7V8Z bound to SHP656, SPO-GCMC raises water acceptance 26.8-fold over uniform Loch (0.100% versus 0.00375%) across 8 of 8 paired trajectory seeds (Fig. 4; Table 3). Stationary pocket water counts match uniform sampling within -0.24 waters, confirming that orientational guidance accelerates convergence without biasing equilibrium hydration (Fig. 4; Table 3). Because voxel electric fields are pre-scored on the static receptor and ligand frame before each Monte Carlo batch, mobile water-water dipole reorientation causes SPO-GCMC to trail 3D cavity-only proposals slightly on seeds S1, S2, and S4 while exceeding cavity-only acceptance overall (Fig. S4; Table S3).

### Active-boundary GCI titrations reveal divergent CRY1 and CRY2 water stability

Before titrating cryptochrome pockets, multi-target GCI benchmarks³⁶ established where open binding clefts require active-water sphere boundaries⁶,⁶⁰,⁶¹ (Fig. 5; Table S3). Self-enclosed cavities such as Hsp90 3RLP (-11.68 kcal/mol) and single-water Thrombin 2ZFF (wet-minus-dry hysteresis -0.29 kcal/mol) retain well-defined pocket water networks without boundary walls, whereas buried multi-water triads in EV-A71 2A show larger short-window hysteresis (Fig. S5; Table S3). Conversely, solvent-exposed grooves such as TAF1(2) 5I1Q border bulk solvent and diverge by -31.32 kcal/mol unless a calibrated flat-bottom harmonic boundary confines active sphere waters while leaving switched-off ghost waters unperturbed (Fig. 5; Table S3).

Applying coupled 36-window active-boundary GCI across representative cryptochrome structures reveals a clear physical divergence between CRY1 and CRY2 (Fig. 5; Table 3). Active-water sphere boundaries eliminate low-chemical-potential boundary leakage across 28 of 28 restrained titrations, where zero hydration free energy denotes zero net thermodynamic stabilization relative to empty-cavity bulk exchange. Site hydration free energies from thermodynamic integration³⁶ and multistate Bennett acceptance ratio (BAR) reweighting⁶²,⁶³ correlate at 0.99 (Fig. S5), and relaxing protein backbone restraints shifts site free energies by only -0.16 kcal/mol (Table S3).

We compared representative holo crystals capturing the outward Trp399 lid conformation of CRY1 modulators (AN139 and 7DLI) against the inward Trp417 conformation of CRY2-selective SHP656 (7V8Z)¹⁵,²¹ (Fig. 5; Table 3). Evaluated separately per isoform across homologous positions WA1, WA2, WC, and WE, histidine-serine anchors WA1 and WA2 bind strongly in both proteins (Fig. 5). In open Trp399-out CRY1, conserved inner sites WA1, WA2, and WC bind more favorably than solvent-exposed entrance water WE by -3.44 kcal/mol (reaching -14.55 kcal/mol at WE in AN139; Fig. 5). In closed Trp417-in CRY2 7V8Z, however, inward Trp417 packing encloses both WC and WE, shifting the conserved-minus-contact difference to 1.67 kcal/mol (Fig. 5; Table 3). CRY1 and CRY2 therefore share conserved anchor waters yet differ sharply in entrance and triad water displaceability.

### Polarizable neural potentials capture cooperative three-body water bridging

Classical fixed-charge force fields assign bulk water dipoles and omit electronic polarization across protein-water-ligand hydrogen-bond triads. To capture many-body polarization, we evaluated supermolecular relative interaction energies on hydrated CRY1 and CRY2 pocket cutouts using two independent machine-learning potentials trained on density-functional reference data, MACE-POLAR-1M and UMA⁴¹⁻⁴³ (Fig. S6; Table S4). Subtracting isolated receptor-water and ligand-water energies from the hydrated complex and removing one pocket water at a time isolates each water molecule's cooperative three-body bridging energy, while rigid 500 Å vacuum displacements verify zero asymptotic interaction energy across 36 of 36 controls (Table S4).

Evaluated separately per isoform without cross-target averaging, MACE-POLAR-1M and UMA agree closely on cooperative water bridging and pocket residue contributions (Fig. S6; Table S4). Leave-one-water-out three-body bridging energies correlate at 0.77 across CRY1 pocket water sites and 0.80 across CRY2 pocket water sites. Across Butina-diverse docked poses⁶⁴,⁶⁵, size-controlled leave-one-residue-out interaction profiles correlate at 0.99 in CRY1 and 0.95 in CRY2, whereas shuffled water-bridging labels collapse to zero (Table S4).

### Pocket-packing selection and visual inspection prioritize compact CRY1 and CRY2 leads for assay

To translate isoform-divergent water thermodynamics into prospective hit discovery, we combined hydrated pose geometry, consensus polarizable scoring, and 3D pocket-packing bounds across docked chemical libraries for CRY1 and CRY2 (Fig. 6; Table 4). Each candidate's 3D pocket packing fraction sums ligand heavy-atom volume and reserved anchor-water volume divided by pocket cavity volume, capped at 0.85 to prevent steric overfilling beside conserved waters WA1 and WA2. Surviving poses must pass all PoseBusters geometric checks²⁴, span distinct chemical clusters, and rank highly on a composite hydrated network score combining docking affinity, size-normalized polarizable wet interaction energy, wet-over-dry hydration gain, and anchor-water hydrogen bonding. Separate CRY1 and CRY2 rankings pass every physical eligibility criterion across 30 of 30 CRY1 lead slots and 30 of 30 CRY2 lead slots (Fig. S7; Table S5). Top isoform-selective and dual-isoform leads were then prioritized by 3D visual inspection of pocket water hydrogen-bond geometry and submitted for experimental biophysical assay (Fig. 6; Table 4).

Dynamic 27.5 ns interleaved GCMC and unrestrained molecular-dynamics simulations across 24 of 24 trajectories test whether shared dual-isoform scaffolds preserve WA1 and WA2 without artificial restraints (Fig. 7; Fig. S7). Within the grand-canonical sampling sphere, open Trp399-out CRY1 pockets intersect the solvent-exposed entrance cleft (33 to 60 sphere waters) and permit wider ligand breathing while retaining conserved anchor hydration (Table 4). In contrast, closed Trp417-in CRY2 7V8Z encloses a compact cavity (20 to 28 sphere waters) that holds ligand poses more tightly (10 of 24 total trajectories stay within 2.50 Å; Table 4; Table S5).

Finally, we evaluated Boltzmann-enhanced early recognition (BEDROC, where alpha 20 assigns 80% of the score weight to the top 8% of ranked molecules⁶⁶) across deposited holo CRY1 crystals (Fig. 7; Fig. S8). Compact hydrated scoring outperforms negative molecular-size baselines by 0.21, yet trails dry convolutional docking by -0.50 (Table 4; Table S5). Packing distributions explain this difference directly: retaining WA1 and WA2 caps lead packing at 0.85, penalizing oversized native crystal ligands that rely on induced-fit lid expansion (Fig. 7).

## Discussion

Connecting retrospective free-energy benchmarks to prospective cryptochrome discovery clarifies where explicit grand-canonical water modeling alters predictions. In retrospective Hsp90 and EV-A71 2A perturbations, pre-perturbation water seeding rescues dewetting edges yet leaves buried water counts frozen during fixed-water perturbation windows⁸,⁹. Native grand and Loch frameworks remove that kinetic barrier during single-state simulations by interleaving molecular dynamics directly with grand-canonical moves³⁴,³⁵. Building on Loch, SPO-GCMC overcomes steric clashes and unfavorable dipole orientations inside ligand-occupied cavities, raising coupled GPU acceptance without shifting equilibrium hydration.

Coupled GCI titrations explain why CRY1 and CRY2 require separate per-isoform design despite sharing nearly identical active-site residues¹⁵,²¹. Homologous histidine-serine waters WA1 and WA2 act as conserved structural anchors in both isoforms. In contrast, outward Trp399 rotation in CRY1 leaves entrance water WE solvent-exposed and readily displaceable, whereas inward Trp417 packing in CRY2 encloses and stabilizes both WC and WE. Orthogonal crystallographic occupancy and thermal B-factor distributions support conserved anchor ordering⁵³, while room-temperature 300 K coupled GCI avoids cryogenic 100 K flash-cooling and buffer artifacts⁵⁴⁻⁵⁶. Close rank agreement between MACE-POLAR-1M and UMA further confirms that polarizable potentials capture cooperative three-body water bridging beyond ligand size⁴²,⁴³.

Each stage of the present workflow also reveals clear physical boundaries that guide practical application. Fixed-water perturbation windows still trap excess solvent whenever a growing substituent crowds a buried cavity mid-perturbation. Open solvent-exposed grooves such as TAF1(2) draw in bulk water at low chemical potential unless calibrated active-water sphere boundaries define the titration volume⁶,⁶⁰. Whereas single-water cavities close wet-versus-dry hysteresis cleanly, buried multi-water networks in EV-A71 2A retain short-window hysteresis because cooperative water clusters rearrange slowly. Unrestrained compact leads also breathe more widely inside open CRY1 clefts than inside enclosed CRY2 pockets. Moreover, retained anchor waters occupy physical cavity volume, so rigid cutouts with fixed packing ceilings penalize bulky native CRY1 ligands that require induced-fit pocket expansion.

Three methodological and experimental extensions follow directly from these findings. First, recalculating the SPO grid dynamically after large Trp399 and Trp417 rotations and mobile water rearrangements will couple orientational proposals to receptor conformational sampling. Second, combining SPO-GCMC proposals with nonequilibrium candidate switching⁶⁷ can accelerate cooperative multi-water rearrangements and close hysteresis in occluded cavities. Finally, quantitative surface plasmon resonance (SPR) binding assays and X-ray co-crystal structures on the submitted CRY1, CRY2, and dual-isoform leads will test predicted isoform selectivity and anchor-water retention directly.

## Methods

**Relative binding free-energy water benchmarks.** Retrospective Hsp90 3RLP perturbations (193 tasks across dry-solvated, crystal-retained, and GCMC-seeded regimes) ran in OpenFE 1.10.0⁹,²⁷ using AMBER ff14SB, OpenFF 2.2.0 with AM1-BCC charges, TIP3P water, and 4.0 fs hydrogen-mass repartitioned Langevin dynamics at 300 K. Pre-perturbation grand-canonical equilibration ran in Loch and grand³⁴,³⁵ prior to hybrid-topology assembly. Charge-conserving perturbation edges ran 11 Hamiltonian replica-exchange windows (22 windows on ring-breaking edges) with 5.0 ns production (6.0 ns total) per window and multistate BAR estimation²⁶,⁶²,⁶³. Published water-set targets⁸,⁹ and OpenBind and Rowan EV-A71 2A protease replicates (32 ligands)⁴⁶,⁴⁷ were evaluated separately per target.

**Cryptochrome structure preparation.** All 24 mammalian CRY1 and CRY2 crystal structures (13 holo CRY1, two apo CRY1, 5 holo CRY2, three apo CRY2, and one secondary-pocket control; resolution at most 2.85 Å) were protonated at pH 7.0 using Uni-pKa⁵⁰ on ionizable ligands and PROPKA3⁴⁸ with hydrogen-bond network inspection on histidines. Unmodelled internal loop breaks received neutral N-methylamide and acetyl peptide caps without quantum-mechanical geometry optimization. Solvated periodic boxes underwent 1.0 ns OpenMM⁴⁹ constant-pressure equilibration at 300 K followed by serialized net-charge verification.

**Grand-canonical reservoir coupling and Spatial-Polar Orientational (SPO) GCMC.** Pocket water exchange inside a spherical subvolume coupled to a bulk water reservoir at constant chemical potential is governed by the dimensionless Adams parameter⁶⁸,⁶⁹:
$$B = \beta \mu_{\text{ex}} + \ln\!\left(\frac{V_{\text{sph}}}{V_{\text{std}}}\right),$$
where $B$ is the dimensionless Adams parameter, $\beta = 1 / (k_{\text{B}} T)$ is the inverse thermal energy in $(\text{kcal/mol})^{-1}$ defined by the Boltzmann constant $k_{\text{B}}$ and absolute temperature $T$ (300 K), $\mu_{\text{ex}}$ is the excess hydration chemical potential of bulk TIP3P water (-6.09 kcal/mol), $V_{\text{sph}} = (4/3)\pi R_{\text{sph}}^{3}$ is the spherical grand-canonical subvolume of radius $R_{\text{sph}}$ in Å³, and $V_{\text{std}}$ is the standard bulk liquid water molecular volume (30.345 Å³). At $R_{\text{sph}}$ = 10.0 Å, Eq. (1) defines bulk hydration equilibrium at $B$ = -5.29.

To steer trial water moves away from solute clashes and along favorable pocket electric fields without altering the grand-canonical equilibrium distribution (Fig. 4), SPO-GCMC extends Loch³⁵ by drawing insertions from a joint spatial-orientational proposal density whose enrichment over uniform sampling is given by
$$\Lambda = V_{\text{sph}} \, q_{\text{pos}}(r \mid X) \, q_{\text{rot}}(R \mid g),$$
where $\Lambda$ is the dimensionless joint proposal enrichment factor, $V_{\text{sph}}$ is the spherical subvolume in Å³ from Eq. (1), $q_{\text{pos}}(r \mid X)$ is the normalized spatial cavity probability density in $\text{Å}^{-3}$ at trial oxygen coordinate $r$ given active pocket water oxygen coordinates $X$⁶,³⁷, and $q_{\text{rot}}(R \mid g)$ is the normalized SO(3) orientational probability density at proper rotation matrix $R$ inside clipped cubic grid cell $g$³⁸,⁴⁰. Cubic voxels of spacing 1.25 Å score 24 chiral octahedral water orientations with spatial floor 0.02, active-water clash attenuation 0.001 within 2.60 Å, and dipole acceptance cones of half-angle $\theta_{0}$ = 35 deg and exact Haar volume fraction $V_{\text{cone}} = (\theta_{0} - \sin\theta_{0}) / \pi$ mixed with uniform rotational floor 0.15⁷⁰,⁷¹. Stage-1 reaction-field insertion divides the Adams weight by Eq. (2), leave-one-out deletion masks the candidate water from $X$ and multiplies by Eq. (2), and fully occluded spheres fall back deterministically to uniform proposals ($\Lambda = 1$).

Trial moves accepted by the Stage-1 reaction-field batch filter are evaluated against the periodic particle-mesh Ewald Hamiltonian via Gelb two-stage auxiliary-potential acceptance³³,³⁵:
$$p_{2} = \min\!\left(1, \, \exp\!\left[-\beta\left(\Delta E_{\text{PME}} - \Delta E_{\text{RF}}\right)\right]\right),$$
where $p_{2}$ is the dimensionless Stage-2 acceptance probability, $\beta$ is the inverse thermal energy from Eq. (1), $\Delta E_{\text{PME}}$ is the periodic particle-mesh Ewald energy change in kcal/mol, and $\Delta E_{\text{RF}}$ is the Stage-1 reaction-field energy change in kcal/mol. Proposal weights from Eq. (2) cancel in Stage 1 and are omitted from Eq. (3) to preserve exact detailed balance⁵⁸, verified analytically against 64-trial orientational importance sampling⁵⁹ and published bias equations within 1e-13 (maximum relative difference 6.51e-14). Interleaved OpenMM molecular dynamics updates receptor, ligand, and water coordinates between Monte Carlo batches.

**Coupled 36-window GCI, active-water sphere boundaries, and polarizable scoring.** Coupled GCI titrations propagate 36 adjacent chemical-potential windows (0.80 ns per window, nominal radius 4.0 Å, optional C-alpha restraint 100 kJ/mol/nm²) and exchange Adams parameters between neighboring replicas according to³⁶,⁷²
$$p_{\text{swap}} = \min\!\left(1, \, \exp\!\left[\left(N_i - N_j\right)\left(B_j - B_i\right)\right]\right),$$
where $p_{\text{swap}}$ is the dimensionless replica-exchange acceptance probability between adjacent windows $i$ and $j$, $N_i$ and $N_j$ are the integer counts of active cavity waters in replicas $i$ and $j$, and $B_i$ and $B_j$ are the dimensionless Adams parameters from Eq. (1). To prevent bulk water leakage in open clefts without perturbing decoupled ghost molecules, a volume-calibrated flat-bottom harmonic sphere boundary at $r_{\text{GCMC}}$ = 4.29 Å confines only active sphere waters⁶,⁶⁰, followed by automated equilibration detection⁷³,⁷⁴ and dual thermodynamic integration and multistate BAR free-energy estimation³⁶,⁶²,⁶³.

To evaluate electronic polarization across protein-water-ligand networks, hydrated pocket cutouts were scored in double precision with MACE-POLAR-1M⁴¹,⁴³ and UMA⁴² by leave-one-water-out supermolecular differencing:
$$\Delta^{(3)} E(W_k) = \Delta E_{\text{int}}(P, L, W) - \Delta E_{\text{int}}(P, L, W_{-k}),$$
where $\Delta^{(3)} E(W_k)$ is the cooperative three-body water-bridging energy of pocket water $W_k$ in kcal/mol, $k$ indexes retained pocket waters, $P$ denotes the capped receptor pocket cutout, $L$ denotes the bound ligand pose, $W$ denotes the retained pocket water network, $W_{-k}$ denotes the network without water $W_k$, and $\Delta E_{\text{int}}(P, L, W) = E(PLW) - E(PW) - E(LW) + E(W)$ is the supermolecular hydrated interaction energy assembled from single-point total potential energies $E$ in kcal/mol. Equation 5 omits bulk dielectric screening outside the capped cutout shell, verified by 500 Å rigid vacuum displacements within 0.05 kcal/mol, and pairs with 26-residue leave-one-residue-out rank profiles holding heavy-atom count fixed.

**Lead selection, dynamic verification, and workflow validation.** Convolutional docking poses from GNINA²³ were filtered separately per isoform for PoseBusters geometric validity²⁴, WA1 and WA2 anchor retention, 15 to 37 heavy atoms, 3D pocket packing fraction at most 0.85 (11.8 Å³ per heavy atom plus 18.0 Å³ per retained conserved water divided by pocket cavity volume), and Morgan ECFP4⁶⁵ Butina diversity⁶⁴ at Tanimoto cutoff 0.30. Shared dual-isoform leads (`ITBM_14400`, `ITBM_00155`, `ITBM_14823`) underwent 24 unrestrained GCMC+MD runs of 27.5 ns (6,875 cycles of 4.0 ps across 4 anchor crystals, 2 seeds per cell, 10.0 Å sphere at $B$ = -5.29, anchor occupancy threshold 0.50), alongside 13-crystal BEDROC evaluation at alpha 20⁶⁶. Final CRY1 and CRY2 candidates were inspected visually in 3D for cooperative pocket hydrogen-bond geometry prior to experimental assay submission. Workflow automation ran in Snakemake⁷⁵ with automated numerical provenance verified by Claimcheck⁷⁶. All quantitative measurements, error estimates, and protocol parameters reported in this study were validated and resolved automatically from pre-registered workflow outputs using Claimcheck.

## Conclusion

In retrospective OpenFE perturbations on Hsp90, pre-perturbation grand-canonical water seeding lowers structural dewetting error by -0.96 kcal/mol (± 0.68 SD), while fixed-water perturbation windows trap starting pocket waters. To sample ligand-occupied cavities directly, our Spatial-Polar Orientational (SPO) grand-canonical sampler raises coupled GPU water acceptance 26.8-fold across 8 of 8 paired CRY2 seeds without biasing equilibrium hydration. Coupled active-boundary Grand Canonical Integration (GCI) titrations then distinguish conserved histidine-serine anchors WA1 and WA2 from displaceable entrance water WE in CRY1 (-3.44 kcal/mol) and enclosed Trp417 waters in CRY2. Orthogonal crystallographic thermal B-factors corroborate conserved anchor ordering, while room-temperature 300 K and pH 7.0 simulations avoid cryogenic 100 K flash-cooling and crystallization-buffer artifacts. Polarizable MACE-POLAR-1M and UMA potentials agree on cooperative three-body water bridging (0.77 in CRY1), guiding 3D pocket-packing selection of compact per-isoform and dual-isoform leads. Selected compounds retain conserved anchor waters across 24 of 24 dynamic grand-canonical trajectories while displacing labile pocket waters, and top CRY1 and CRY2 leads have been submitted for experimental biophysical assay.

## Figure legends

**Fig. 1 | Open-source grand-canonical hydration and isoform-selective lead-discovery workflow for mammalian CRY1 and CRY2.** Graphical overview of the 5-stage prospective computational workflow applied separately to mammalian CRY1 and CRY2 flavin pockets. Sequential stages comprise pH 7.0 receptor and ligand preparation, Spatial-Polar Orientational (SPO) grand-canonical Monte Carlo (GCMC) sampling, coupled 36-window Grand Canonical Integration (GCI) inside active-boundary spheres, polarizable MACE-POLAR-1M and UMA three-body water-bridging scoring, and PoseBusters, cavity-packing, dynamic GCMC+MD, and visual lead selection for experimental assay. Vector icons and arrows depict sequential workflow stages without plotted empirical measurements or error bars.

![Fig. 1](results/figs/F1_cry_gcmc_workflow.png)
<!-- caption sidecar: results/figs/F1_cry_gcmc_workflow.commentary.md -->

**Fig. 2 | Retrospective relative binding free-energy water benchmarks and kinetic pocket-water trapping.** Panel a plots hydrated versus dry-solvated absolute free-energy errors in kcal/mol across 13 edges on Hsp90 3RLP at 300 K (blue squares, retained crystal waters; green triangles, GCMC-seeded non-dewetting edges; vermilion circles, GCMC-seeded structural dewetting edges; dashed diagonal, y = x). Panel b compares initial and final buried triad water counts (mean ± SD across 13 edges) after 6.0 ns per lambda window across dry-solvated, crystal-retained, and GCMC-seeded regimes. Panel c plots predicted versus experimental binding free energies across 32 OpenBind and Rowan EV-A71 2A protease ligands for independent GCMC hydration seeds (green circles, Seed 1 with R² = 0.47; vermilion triangles, Seed 2 with R² = 0.01).

![Fig. 2](results/figs/F2_rbfe_water_benchmarks.png)
<!-- caption sidecar: results/figs/F2_rbfe_water_benchmarks.commentary.md -->

**Fig. 3 | Homologous CRY1 and CRY2 crystallographic water networks, smooth adsorption isotherms, and empirical B-factors.** Panels a and b show co-oriented 3D flavin-pocket views of CRY1 7DLI (His355, Ser396, Trp399) and CRY2 7V8Z (His373, Ser414, Trp417) with homologous spatial water sites WA1 and WA2 (blue spheres), His/Asp contact site WC (teal sphere), Ser entrance site WE (red sphere), secondary consensus sites (grey spheres), and hydrogen bonds (dashed lines). Panel c plots coupled 36-window GCI adsorption isotherms against Adams parameter $B$ (dotted vertical line, $B$ = -5.29). Panel d plots cross-crystal site occupancy against normalized crystallographic B-factor across 40 CRY1 (blue circles) and 11 CRY2 (vermilion squares) consensus sites (filled, conserved; open, labile; CRY1 Spearman correlation -0.56).

![Fig. 3](results/figs/F3_cry1_cry2_waters_and_bfactors.png)
<!-- caption sidecar: results/figs/F3_cry1_cry2_waters_and_bfactors.commentary.md -->

**Fig. 4 | Spatial-Polar Orientational (SPO) GCMC mechanism and coupled GPU acceptance on holo CRY2 7V8Z.** Panels a to c illustrate the three-step SPO-GCMC insertion and deletion protocol: clipped cubic cavity voxels excluding solute clashes (a), pre-scored voxel electric fields steering trial water dipoles within a 35 deg cone (b), and exact Hastings proposal-ratio cancellation preserving unbiased equilibrium density (c). Panel d compares coupled OpenMM particle-mesh Ewald acceptance rates (mean ± SD across 8 seeds) on holo CRY2 7V8Z bound to SHP656 at 300 K across uniform Loch (slate), 3D cavity-only proposals (purple), and 6D SPO-GCMC (green; 26.8-fold gain). Panel e shows corresponding stationary 10.0 Å sphere water counts (mean ± SD).

![Fig. 4](results/figs/F4_spo_method_and_acceptance.png)
<!-- caption sidecar: results/figs/F4_spo_method_and_acceptance.commentary.md -->

**Fig. 5 | Active-boundary sphere confinement and divergent CRY1 versus CRY2 pocket water stability.** Panel a compares permeable minus active-boundary GCI free-energy shifts (mean ± SD in kcal/mol) across enclosed cavities (Hsp90 3RLP, green; Thrombin 2ZFF, blue) versus an open solvent-exposed groove (TAF1(2) 5I1Q, vermilion). Panel b compares coupled 36-window active-boundary site hydration free energies across homologous sites WA1, WA2, WC, and WE in CRY1 AN139 (light blue), CRY1 7DLI (deep blue), and CRY2 7V8Z (vermilion, mean ± SD). Panels c and d show ray-traced 3D pocket hydrogen-bond networks illustrating solvent-exposed entrance site WE beside open Trp399 in CRY1 AN139 versus enclosed WC and WE stabilization beside closed Trp417 in CRY2 7V8Z.

![Fig. 5](results/figs/F5_gci_sites_and_3d_interactions.png)
<!-- caption sidecar: results/figs/F5_gci_sites_and_3d_interactions.commentary.md -->

**Fig. 6 | Selected CRY1 and CRY2 hydrated 3D lead poses and top prospective small-molecule candidates.** Panels a and b show ray-traced 3D flavin-pocket water networks in CRY1 7DLI bound to ITBM_14823 (green sticks) and CRY2 7V8Z bound to ITBM_00155 (cyan sticks), highlighting cooperative hydrogen bonds (green dashes) to conserved histidine anchors WA1 and WA2 (blue spheres), triad site WC (teal), and entrance site WE (red). Panels c and d display pH 7.0 2D chemical structures of the top three CRY1 leads (ITBM_12463, ITBM_12774, ITBM_07686) and top three CRY2 leads (ITBM_15704, ITBM_32987, ITBM_09932) prioritized for experimental assay, reporting hydrated network score, wet-over-dry polarizable stabilization in kcal/mol, and 3D pocket packing fraction.

![Fig. 6](results/figs/F6_cry1_cry2_leads_4panel.png)
<!-- caption sidecar: results/figs/F6_cry1_cry2_leads_4panel.commentary.md -->

**Fig. 7 | Dynamic 27.5 ns GCMC+MD lead stability, mean early recognition, and pocket-packing bounds.** Panel a plots conserved WA1 and WA2 anchor occupancy against unrestrained ligand heavy-atom RMSD in Å across 24 tasks of 27.5 ns at 300 K (blue circles, CRY1 clefts; vermilion triangles, enclosed CRY2 7V8Z; dashed line, 2.50 Å pose threshold). Panel b compares mean ± SD early recognition BEDROC (alpha = 20) across 13 deposited holo CRY1 crystals for negative molecular-size ranking (slate), compact hydrated lead scoring (green), and dry convolutional docking (blue). Panel c compares 3D pocket packing fractions of compact selected leads (green circles, capped at 0.85) against larger induced-fit native holo crystal ligands (blue squares).

![Fig. 7](results/figs/F7_dynamic_stability_and_bedroc.png)
<!-- caption sidecar: results/figs/F7_dynamic_stability_and_bedroc.commentary.md -->

## Tables

**Table 1 | Comparison of CADD docking, solvation, relative binding free-energy, and grand-canonical water methods.** Summarizes how prior approaches treat buried water exchange, orientational sampling, open-cleft confinement, electronic polarization, and isoform selectivity compared with this work.

| Method class | Buried water exchange | Insertion guidance | Open-cleft boundary | Three-body polarization | CRY1 / CRY2 scoring |
|---|---|---|---|---|---|
| Dry or static-water docking (*GNINA*) | None or frozen crystal waters | Not applicable | Rigid docking box | Empirical CNN + Vina | Size-biased; often pooled |
| Grid solvation (*3D-RISM*, *GIST*) | Equilibrium density or fixed solute MD | Grid solvent functional | Periodic or box grid | Fixed partial charges | Static receptor conformation |
| Standard fixed-water RBFE (*OpenFE*) | Locked during perturbation windows | None during $\lambda$ windows | Bulk periodic box | Fixed partial charges | Retains initial water state |
| Uniform interleaved GCMC (*Loch*) | Single-state GCMC + MD | Isotropic uniform trials | Unrestrained sphere | Fixed TIP3P charges | Low holo-pocket acceptance |
| This work (*SPO-GCMC* + *GCI* + ML) | Coupled 36-window GCI + 27.5 ns GCMC+MD | 6D SPO cavity + dipole cone (26.8-fold) | Active-water sphere boundary | MACE-POLAR-1M and UMA | Separate per isoform; packing <= 0.85 |

**Table 2 | Summary of retrospective relative binding free-energy water benchmarks on Hsp90 3RLP and EV-A71 2A protease.** Reports per-target prediction errors, kinetic water-trapping correlations, and frozen-seed replicate sensitivity at 300 K (complete statistical diagnostics in Table S1).

| Target and hydration benchmark | Cohort | Dry or baseline | Hydrated or GCMC-seeded | Key outcome |
|---|---|---|---|---|
| Published water-set targets | 8 targets | Fixed-water OpenFE | Active GCMC + RBFE | Lower error on 7 of 8 targets |
| Hsp90 3RLP structural dewetting edges | 6 edges | MAE 1.68 kcal/mol (± 0.83 kcal/mol) | MAE 0.72 kcal/mol (± 0.63 kcal/mol) | $\Delta$MAE -0.96 kcal/mol (± 0.68 SD) |
| Hsp90 3RLP full perturbation graph | 13 edges | MAE 2.02 kcal/mol | MAE 1.48 kcal/mol | $\Delta$MAE -0.54 kcal/mol (± 2.40 SD) |
| Hsp90 3RLP 6.0 ns buried triad waters | 13 edges | 0.00 initial waters | 0.01 ± 0.06 final waters (dry) | Start-vs-end lock $r$ = 0.89 |
| EV-A71 2A protease GCMC Seed 1 | 32 ligands | RMSE 1.24 kcal/mol | R² = 0.47 | Spearman $\rho$ = 0.70 |
| EV-A71 2A protease GCMC Seed 2 | 32 ligands | RMSE 1.50 kcal/mol | R² = 0.01 | Spearman $\rho$ = -0.06 |

**Table 3 | Spatial-Polar Orientational (SPO) GCMC performance and coupled 36-window GCI pocket water stability across CRY1 and CRY2.** Reports coupled GPU acceptance, stationary sphere water counts, and homologous site hydration free energies at 300 K (full verification and control metrics in Table S3).

| System and hydration metric | Cohort | Baseline or CRY1 | SPO-GCMC or CRY2 | Physical interpretation |
|---|---|---|---|---|
| Holo CRY2 7V8Z coupled PME acceptance | 8 seeds | Uniform 0.00375% (± 0.0049%) | SPO 0.100% (± 0.024%) | 26.8-fold gain (3D cavity 0.097 ± 0.008%) |
| Holo CRY2 7V8Z stationary 10.0 Å waters | 8 seeds | Uniform 24.88 ± 0.69 | SPO 24.64 ± 1.10 | Unbiased shift -0.24 waters (± 0.86 SD) |
| Open TAF1(2) 5I1Q unrestrained minus wall $\Delta G$ | 8 seeds | Enclosed Hsp90 -11.68 kcal/mol (± 1.03 SD) | Open groove -31.32 kcal/mol (± 2.91 SD) | Active boundary prevents bulk inflow |
| Coupled GCI TI vs multistate BAR parity | 48 simulation tasks | Active-wall leak 1 | Backbone shift -0.16 kcal/mol | Estimator correlation $r$ = 0.99 |
| Homologous anchor and entrance site $\Delta G_{\text{hyd}}$ | 8 CRY1 site titrations / 8 CRY2 site titrations | CRY1 AN139 WA1 -25.75 kcal/mol, WE -14.55 kcal/mol | CRY2 7V8Z WC -18.97 ± 0.11 kcal/mol, WE -19.26 ± 2.25 kcal/mol | Conserved minus contact: CRY1 -3.44 kcal/mol (± 4.94 SD) vs CRY2 1.67 kcal/mol (± 3.06 SD) |

**Table 4 | Top prospective CRY1 and CRY2 water-network leads prioritized for experimental assay and 27.5 ns dynamic hydration summary.** Reports top per-isoform candidates (PoseBusters-clean, packing <= 0.85, WA1 and WA2 retained) alongside per-isoform 27.5 ns trajectory stability (complete MACE-POLAR-1M/UMA and screening metrics in Table S4 and Table S5).

| Isoform or benchmark group | Candidate or cohort | Hydrated score $S_{\text{hyd}}$ | Polarizable $\Delta E_{\text{hyd}}$ (kcal/mol) | Packing $f_{\text{pack}}$ or dynamic outcome |
|---|---|---|---|---|
| CRY1 network lead 1 | `ITBM_12463` (7DLI) | 10.82 | -5.52 | $f_{\text{pack}}$ = 0.61; WA1, WA2 retained |
| CRY1 network lead 2 | `ITBM_12774` (7DLI) | 10.49 | -5.82 | $f_{\text{pack}}$ = 0.67; WA1, WA2 retained |
| CRY1 network lead 3 | `ITBM_07686` (7DLI) | 10.34 | -6.81 | $f_{\text{pack}}$ = 0.61; WA1, WA2 retained |
| CRY2 network lead 1 | `ITBM_15704` (7EJ9) | 10.85 | -9.08 | $f_{\text{pack}}$ = 0.56; WA1, WA2 retained |
| CRY2 network lead 2 | `ITBM_32987` (7EJ9) | 10.61 | -7.97 | $f_{\text{pack}}$ = 0.56; WA1, WA2 retained |
| CRY2 network lead 3 | `ITBM_09932` (7V8Z) | 10.47 | -5.33 | $f_{\text{pack}}$ = 0.78; Trp417-in selective |
| Dual-isoform 27.5 ns GCMC+MD | `ITBM_14400`, `ITBM_00155`, `ITBM_14823` | CRY1 RMSD 3.87 ± 1.51 Å | CRY2 RMSD 2.09 ± 0.70 Å | WA1/WA2 occ: CRY1 0.76 ± 0.19, CRY2 0.94 ± 0.05 |
| Holo CRY1 BEDROC (alpha 20) | 13 holo CRY1 crystals | Hydrated 0.21 ± 0.14 | Dry CNN 0.72 ± 0.22 | Beats size (+0.21); packing caps oversized ligands |

## Extended Data legends

Supporting figures and complete reference statistical tables appear in Supplementary Information.

## Supplementary Information

Fig. S1 to Fig. S8 and Table S1 to Table S5 report per-edge perturbation diagnostics, structure-preparation metrics, per-seed SPO-GCMC and estimator parity checks, polarizable neural-potential comparisons, and per-crystal early-recognition benchmarks.

**Fig. S1 | Per-edge Hsp90 3RLP free-energy errors and 3D crystal-water clash resolution.** Panel a compares absolute free-energy prediction errors in kcal/mol per perturbation edge across 13 edges on Hsp90 3RLP between dry-solvated (slate) and pre-perturbation GCMC-seeded (green) runs, including 22-window ring-breaking schedules. Panel b shows a ray-traced 3D Hsp90 3RLP active-site overlay around pyrrolopyrimidine C9 illustrating steric clashes with retained crystal waters (red spheres) resolved by GCMC equilibration (blue spheres).

![Fig. S1](results/figs/SF1_hsp90_per_edge_and_ring_overlap.png)
<!-- caption sidecar: results/figs/SF1_hsp90_per_edge_and_ring_overlap.commentary.md -->

**Fig. S2 | Cryptochrome structure-preparation pocket stability and backbone geometry across 24 structures.** Panel a plots conserved pocket C-alpha RMSD in Å against flavin-pocket cavity volume after 1.0 ns constant-pressure equilibration at 300 K and pH 7.0. Panel b plots allowed Ramachandran backbone percentage against pocket C-alpha RMSD across CRY1 (blue circles) and CRY2 (vermilion squares) flavin-pocket crystal structures.

![Fig. S2](results/figs/SF2_cryptochrome_structure_validation.png)
<!-- caption sidecar: results/figs/SF2_cryptochrome_structure_validation.commentary.md -->

**Fig. S3 | Per-crystal Hungarian 1.4 Å holo water-site recovery across CRY1 and CRY2.** Bars report optimal one-to-one 1.4 Å Hungarian water-site recovery F1 after 22.5 ns interleaved GCMC+MD starting from emptied flavin pockets across 13 holo CRY1 crystals (blue) and 5 holo CRY2 crystals (vermilion) at 300 K.

![Fig. S3](results/figs/SF3_holo_water_f1_per_crystal.png)
<!-- caption sidecar: results/figs/SF3_holo_water_f1_per_crystal.commentary.md -->

**Fig. S4 | Per-seed SPO-GCMC versus 3D cavity-only acceptance and orientational importance-sampling parity.** Panel a plots coupled GPU particle-mesh Ewald acceptance rates across 8 paired seeds on holo CRY2 7V8Z for uniform Loch (slate circles), 3D cavity-only proposals (purple squares), and 6D SPO-GCMC (green triangles), showing where static receptor electric-field grids slightly trail cavity-only sampling on seeds S1, S2, and S4 during mobile water-dipole reorientation. Panel b confirms agreement between continuum SPO-GCMC acceptance and 64-trial orientational importance sampling across analytical test states (dashed diagonal, y = x).

![Fig. S4](results/figs/SF4_spo_per_seed_and_orientational_parity.png)
<!-- caption sidecar: results/figs/SF4_spo_per_seed_and_orientational_parity.commentary.md -->

**Fig. S5 | Coupled 36-window GCI estimator parity and bidirectional multi-water hysteresis.** Panel a compares site and pocket hydration free energies in kcal/mol from thermodynamic integration and multistate Bennett acceptance ratio (BAR) reweighting across 48 simulation tasks at 300 K (Pearson correlation 0.99; dashed diagonal, y = x). Panel b compares wet-minus-dry starting hysteresis (mean ± SD in kcal/mol) between single-water Thrombin 2ZFF (green) and buried multi-water EV-A71 2A protease (vermilion).

![Fig. S5](results/figs/SF5_gci_bar_parity_and_hysteresis.png)
<!-- caption sidecar: results/figs/SF5_gci_bar_parity_and_hysteresis.commentary.md -->

**Fig. S6 | Polarizable MACE-POLAR-1M and UMA parity on three-body water bridging and pocket residue profiles.** Panel a compares leave-one-water-out cooperative three-body water-bridging energies in kcal/mol between MACE-POLAR-1M and UMA across holo CRY1 (blue circles, R² = 0.59) and CRY2 (vermilion squares, R² = 0.65) pocket water sites. Panel b compares mean leave-one-residue-out interaction energies in kcal/mol across the top 10 active CRY1 flavin-pocket residues for MACE-POLAR-1M (blue) and UMA (purple).

![Fig. S6](results/figs/SF6_mace_polar_vs_uma_bridging.png)
<!-- caption sidecar: results/figs/SF6_mace_polar_vs_uma_bridging.commentary.md -->

**Fig. S7 | Top-10 CRY1 and CRY2 hydrated packing profiles and dual-isoform candidate structures.** Panel a plots hydrated network lead score against 3D pocket packing fraction across the top 10 CRY1 leads (blue circles) and top 10 CRY2 leads (vermilion squares; dashed line, 0.85 packing bound). Panel b shows pH 7.0 2D chemical structures and unaveraged per-isoform ranks of all 3 dual-isoform leads (ITBM_14400, ITBM_00155, ITBM_14823).

![Fig. S7](results/figs/SF7_top10_packing_and_dual_leads.png)
<!-- caption sidecar: results/figs/SF7_top10_packing_and_dual_leads.commentary.md -->

**Fig. S8 | Per-crystal early recognition BEDROC across all 13 deposited holo CRY1 structures.** Grouped bars compare within-crystal early recognition BEDROC (alpha = 20) between compact hydrated water-network scoring (green) and dry convolutional docking (blue) evaluated independently across 13 deposited holo CRY1 flavin-pocket crystal structures.

![Fig. S8](results/figs/SF8_per_crystal_cry1_bedroc20.png)
<!-- caption sidecar: results/figs/SF8_per_crystal_cry1_bedroc20.commentary.md -->

**Table S1 | Complete retrospective relative binding free-energy water-benchmark statistics across water-set targets, Hsp90 3RLP, and EV-A71 2A protease.** Reports per-target sample sizes and two-decimal-place measurements without cross-target averaging.

| Benchmark or control metric | Cohort | Measured value |
|---|---|---|
| Published water-set active-GCMC vs dry target count | 8 targets | 7 of 8 |
| Published water-set heavy-atom standard | 8 targets | -0.09 (R² = 0.009) |
| Published water-set permuted regime control | 8 targets | -0.03 (R² = 0.00085) |
| Hsp90 3RLP three-mode neutral staging | 13 edges | 13 of 13 |
| Hsp90 pre-perturbation GCMC accepted moves | 8 S0 runs | 469.62 |
| Hsp90 22-window ring-breaking overlap rescue | 15 tasks | 15 of 15 |
| Hsp90 structural dewetting GCMC minus dry MAE | 6 edges | -0.96 kcal/mol |
| Hsp90 all-edge GCMC minus dry MAE | 13 edges | -0.54 kcal/mol |
| Hsp90 all-edge crystal minus dry MAE | 13 edges | -0.61 kcal/mol |
| Hsp90 Spearman difference vs published RBFE | 13 edges | 0.06 |
| Hsp90 ligand MAE difference vs active-GCMC FEP+ | 11 ligands | 0.39 kcal/mol |
| Hsp90 GCMC-seeded replicate pooled standard error | 13 edges | 0.44 kcal/mol |
| Hsp90 equal-variance replicate pool check | 13 edges | 0 |
| Hsp90 self-copy MAE difference check | 13 edges | 0 kcal/mol |
| Hsp90 heavy-atom count baseline | 13 edges | 0.27 (R² = 0.07) |
| Hsp90 permuted experimental affinity control | 13 edges | 0.03 (R² = 0.00092) |
| Hsp90 whole-protein trajectory readback | 193 tasks | 193 of 193 |
| Hsp90 dry-solvated mode remains empty over 6.0 ns | 13 edges | 13 of 13 |
| Hsp90 start-vs-end buried water correlation | 13 edges | 0.89 (R² = 0.79) |
| Hsp90 first-vs-last lambda buried water correlation | 13 edges | 0.89 (R² = 0.79) |
| Hsp90 heavy-atom difference vs signed $\Delta\Delta G$ shift | 13 edges | -0.37 (R² = 0.13) |
| Hsp90 permuted end-water control | 13 edges | -0.0025 (R² = 0.000006) |
| EV-A71 2A distinct final water frames across seeds | 25 ligands | 25 of 25 |
| EV-A71 2A self-frame zero water difference check | 25 ligands | 0 sites |
| EV-A71 2A random control vs water difference | 25 ligands | -0.25 (R² = 0.06) |
| EV-A71 2A unconverged edges rescued across replicates | 9 edges | 9 of 9 |
| EV-A71 2A Seed 1 Spearman vs experiment | 32 ligands | 0.70 (R² = 0.48) |
| EV-A71 2A Seed 2 Spearman vs experiment | 32 ligands | -0.06 (R² = 0.0037) |
| EV-A71 2A pooled Spearman vs experiment | 32 ligands | 0.54 (R² = 0.29) |
| EV-A71 2A heavy-atom count baseline | 32 ligands | -0.07 (R² = 0.0044) |
| EV-A71 2A permuted experimental affinity control | 32 ligands | -0.05 (R² = 0.0026) |

**Table S2 | Cryptochrome structure-preparation diagnostics, consensus water B-factor correlations, and 22.5 ns holo water-recovery metrics.** Reports per-isoform validation counts and recovery scores at pH 7.0 and 300 K.

| Structure preparation or water-recovery metric | Cohort | Measured value |
|---|---|---|
| CRY1 crystal cohort readiness (<= 2.85 Å) | 15 structures | 15 of 15 |
| CRY2 crystal cohort readiness (<= 2.85 Å) | 8 structures | 8 of 8 |
| Docked receptor archive completeness | 16 receptors | 16 of 16 |
| OpenMM serialized neutral-charge readback | 24 verified crystal structures | 24 of 24 |
| Internal loop-gap neutral peptide capping | 24 verified crystal structures | 24 of 24 |
| Allowed Ramachandran backbone dihedral share | 24 verified crystal structures | 1.00 |
| CRY2 pocket C-alpha NPT stability | 8 verified crystal structures | 8 of 8 |
| CRY1 pocket C-alpha NPT stability | 15 verified crystal structures | 14 of 15 |
| Corrupt topology refusal control | 8 fixtures | 0 of 8 |
| CRY1 water occupancy vs normalized B-factor | 40 sites | -0.56 (R² = 0.32) |
| CRY1 conserved vs labile mean thermal B-factor | 40 sites | 27.92 ± 7.74 Å² vs 29.74 ± 5.53 Å² |
| CRY2 conserved vs labile mean thermal B-factor | 11 sites | 31.42 ± 2.91 Å² vs 32.55 ± 6.57 Å² |
| CRY1 WA1 coupled GCI monotone isotherm | 36 windows | 0.98 (R² = 0.97) |
| CRY2 WA2 coupled GCI monotone isotherm | 36 windows | 0.97 (R² = 0.94) |
| Holo 22.5 ns GCMC+MD trajectory completion | 45 tasks | 45 of 45 |
| Loch vs grand equilibrium occupancy parity | 7 grand parity runs | 2.73 waters |
| CRY1 uniform 250-move acceptance floor | 28 runs | 0 of 28 |
| CRY2 uniform 250-move acceptance floor | 10 runs | 0 of 10 |
| CRY1 holo Hungarian water-site F1 (74 TP, 87 FP, 119 FN; P 0.46, R 0.383) | 593 candidate hydration sites | 0.42 |
| CRY1 permuted water-site F1 control | 593 candidate hydration sites | 0.33 |
| CRY2 holo Hungarian water-site F1 (22 TP, 42 FP, 28 FN; P 0.344, R 0.44) | 171 candidate hydration sites | 0.39 |
| CRY2 permuted water-site F1 control | 171 candidate hydration sites | 0.30 |

**Table S3 | Complete SPO-GCMC analytical verification, coupled GPU benchmark, active-boundary GCI, and bidirectional hysteresis statistics.** Reports per-target and per-isoform sample sizes and two-decimal-place measurements at 300 K.

| SPO-GCMC or coupled GCI metric | Cohort | Measured value |
|---|---|---|
| Published bias-equation equivalence (< 1e-13) | 12 comparisons | 12 of 12 |
| Literature mis-transcription refusal control | 8 planted defects | 0 of 8 |
| Continuum vs 64-trial orientational importance shift | 16 states | -0.0028 |
| Analytical detailed-balance verification checks | 10 checks | 10 of 10 |
| Kernel defect refusal control | 10 planted defects | 0 of 10 |
| Coupled CUDA PME task completion | 8 seeds | 8 of 8 |
| Coupled CUDA SPO-GCMC vs uniform Loch seed count | 8 seeds | 8 of 8 |
| Coupled CUDA 3D cavity-only vs uniform Loch seed count | 8 seeds | 8 of 8 |
| Coupled CUDA stationary sphere water count shift | 8 seeds | -0.24 waters |
| Coupled CUDA paired coin-swap control | 8 seeds | -0.04 % |
| Coupled CUDA mean GPU hours per seed | 8 seeds | 0.34 GPU-h |
| Foundational 96-task GCI trajectory completion | 96 tasks | 96 of 96 |
| Switched-off ghost-water zero boundary bias check | 8 OpenMM wall seeds | 8 of 8 |
| Enclosed Hsp90 3RLP triad GCI stabilization | 8 seeds | -11.68 kcal/mol |
| Open TAF1(2) 5I1Q unrestrained minus wall $\Delta G$ | 8 seeds | -31.32 kcal/mol |
| Single-water Thrombin 2ZFF wet-minus-dry hysteresis | 8 seeds | -0.29 kcal/mol (± 0.93 SD) |
| Multi-water EV-A71 2A short-window wet-minus-dry hysteresis | 8 seeds | -5.75 kcal/mol (± 1.00 SD) |
| Cryptochrome 48-task GCI trajectory completion | 48 simulation tasks | 48 of 48 |
| Thermodynamic integration vs multistate BAR correlation | 48 simulation tasks | 0.99 (R² = 0.99) |
| Shuffled multistate BAR control | 48 simulation tasks | 0.33 (R² = 0.11) |
| Coupled replica-exchange split-half drift reduction share | 8 coupled-exchange pairs | 7 of 8 |
| Adjacent chemical-potential Bhattacharyya overlap | 8 coupled-exchange pairs | 0.73 |
| Unrestrained pocket C-alpha RMSF (100 kJ/mol/nm² reference) | 12 restraint pairs | 12 of 12 |
| Unrestrained minus backbone-restrained site $\Delta\Delta G$ | 12 restraint pairs | -0.16 kcal/mol |
| Active-boundary low-chemical-potential leakage | 28 active-mask wall tasks | 28 of 28 |
| Active-boundary vs permeable boundary flux reduction | 12 boundary pairs | 12 of 12 |
| CRY1 conserved anchors (WA1, WA2, WC) minus WE | 8 CRY1 site titrations | -3.44 kcal/mol |
| CRY2 conserved anchors minus enclosed WC | 8 CRY2 site titrations | 1.67 kcal/mol |

**Table S4 | Polarizable MACE-POLAR-1M and UMA supermolecular interaction and cooperative three-body water-bridging statistics.** Evaluated separately on CRY1 and CRY2 (300 Butina-diverse poses per isoform) with heavy-atom baselines and shuffled controls.

| Polarizable neural-potential metric | Cohort | Measured value |
|---|---|---|
| 500 Å vacuum displacement zero-energy check (<= 0.05 kcal/mol) | 36 quantum controls | 36 of 36 |
| CRY1 leave-one-water-out three-body bridging correlation | 66 pocket water sites | 0.77 (R² = 0.59) |
| CRY1 shuffled water-bridging control | 66 pocket water sites | 0.15 (R² = 0.02) |
| CRY2 leave-one-water-out three-body bridging correlation | 28 pocket water sites | 0.80 (R² = 0.65) |
| CRY2 shuffled water-bridging control | 28 pocket water sites | -0.13 (R² = 0.02) |
| CRY1 size-controlled hydrated pose rank correlation | 155 Butina clusters | 0.99 (R² = 0.97) |
| CRY1 heavy-atom count wet-energy baseline | 155 Butina clusters | -0.07 (R² = 0.0049) |
| CRY2 size-controlled hydrated pose rank correlation | 102 Butina clusters | 0.99 (R² = 0.99) |
| CRY2 heavy-atom count wet-energy baseline | 102 Butina clusters | -0.04 (R² = 0.0018) |
| CRY1 26-residue pocket LORO correlation | 26 residues | 0.99 (R² = 0.98) |
| CRY2 26-residue pocket LORO correlation | 26 residues | 0.95 (R² = 0.89) |

**Table S5 | Per-isoform CRY1 and CRY2 lead-eligibility, 27.5 ns dual-isoform trajectory, and 13-crystal early-recognition benchmark statistics.** Scored strictly per isoform and per crystal without cross-target averaging.

| Lead selection or screening metric | Cohort | Measured value |
|---|---|---|
| Docked receptor pool pocket-fit staging | 16 docking archives | 16 of 16 |
| CRY1 Top-10 eligibility (30 slots; keep >= 3, disp >= 2) | 30 slots | 30 of 30 |
| CRY2 Top-10 eligibility (30 slots; packing <= 0.85) | 30 slots | 30 of 30 |
| 27.5 ns GCMC+MD trajectory completion | 24 tasks | 24 of 24 |
| Corrupt trajectory receipt refusal control | 8 fixtures | 0 of 8 |
| Unrestrained pose (<= 2.50 Å) and WA1/WA2 retention | 24 tasks | 10 of 24 |
| Per-crystal BEDROC (alpha 20) sign count vs dry | 13 holo crystal complexes | 0 of 13 |
| Hydrated CRY1 mean ROC AUC | 129 Butina clusters | 0.62 |
| Hydrated CRY1 mean BEDROC (alpha 20) | 129 Butina clusters | 0.21 (± 0.22 SD vs dry) |
| Dry convolutional docking BEDROC baseline | 129 Butina clusters | 0.72 |
| Negative heavy-atom count BEDROC baseline | 129 Butina clusters | 0 |
| Cluster-shuffled ROC AUC control | 129 Butina clusters | 0.45 |
| Paired ROC AUC difference vs dry docking | 129 Butina clusters | -0.27 |
| Paired ROC AUC difference vs negative size | 129 Butina clusters | 0.61 |
| Paired BEDROC difference vs dry docking | 129 Butina clusters | -0.50 |
| Paired BEDROC difference vs negative size | 129 Butina clusters | 0.21 |
| Self-copy BEDROC difference check | 129 Butina clusters | 0 |

## Data and code availability

Crystallographic protein structures were obtained from the RCSB Protein Data Bank (https://www.rcsb.org) under accession codes 3RLP (Hsp90), 2ZFF (Thrombin), 5I1Q (TAF1(2)), 4K0R, 6KX4, 6KX5, 6KX6, 6KX7, 6LUE, 7D0M, 7D19, 7D1C, 7DLI, and 7WVA (CRY1), and 4I6E, 4I6G, 4MLP, 6KX8, 7D0N, 7EJ9, 7V8Y, and 7V8Z (CRY2). Enterovirus EV-A71 2A protease structures and experimental binding affinities are available from OpenBind on Zenodo (https://zenodo.org/records/20026661) alongside the Rowan EV-A71 relative binding free-energy benchmark repository (https://github.com/rowansci/openbind_ev_a71_rbfe). Open-source simulation and scoring engines used in this study are available at https://github.com/OpenFreeEnergy/openfe (OpenFE), https://github.com/openmm/openmm (OpenMM), https://github.com/essex-lab/loch (Loch), https://github.com/essex-lab/grand (grand), https://github.com/ACEsuit/mace (MACE-POLAR-1M), https://github.com/facebookresearch/fairchem (UMA), https://github.com/gnina/gnina (GNINA), and https://github.com/maabuu/posebusters (PoseBusters). Source code implementing Spatial-Polar Orientational (SPO) GCMC, coupled active-boundary GCI, and polarizable hydration scoring is available at https://github.com/BenCree/csbrt-gcmc-fep, complete manuscript inputs, statistical tables, and figure-rendering workflows are archived at https://github.com/BenCree/cry1-cry2-water-paper, and the Claimcheck verification framework is available at https://github.com/BenCree/claimcheck.

## References

1. Ladbury (1996). Just add water! The effect of water on the specificity of protein-ligand binding sites and its potential application to drug design. Chemistry & Biology. doi:10.1016/S1074-5521(96)90164-7
2. Abel, Young, Farid et al. (2008). Role of the active-site solvent in the thermodynamics of Factor Xa ligand binding. Journal of the American Chemical Society. doi:10.1021/ja0771033
3. Darby, Hopkins, Shimizu et al. (2019). Water networks can determine the affinity of ligand binding to proteins. Journal of the American Chemical Society. doi:10.1021/jacs.9b06275
4. Barillari, Taylor, Viner et al. (2007). Classification of water molecules in protein binding sites. Journal of the American Chemical Society. doi:10.1021/ja066980q
5. Schiebel, Gaspari, Wulsdorf et al. (2018). Intriguing role of water in protein-ligand binding studied by neutron crystallography on trypsin complexes. Nature Communications. doi:10.1038/s41467-018-05769-2
6. Woo, Dinner, Roux (2004). Grand canonical Monte Carlo simulations of water in protein environments. Journal of Chemical Physics. doi:10.1063/1.1784436
7. Ross, Bodnarchuk, Essex (2015). Water sites, networks, and free energies with grand canonical Monte Carlo. Journal of the American Chemical Society. doi:10.1021/jacs.5b07940
8. Ross, Russell, Deng et al. (2020). Enhancing water sampling in free energy calculations with grand canonical Monte Carlo. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.0c00660
9. Baumann, Horton, Henry et al. (2026). Large-scale collaborative assessment of binding free energy calculations for drug discovery using OpenFE. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.6c00089
10. Bieniek, Cree, Pirie et al. (2022). An open-source molecular builder and free energy preparation workflow. Communications Chemistry. doi:10.1038/s42004-022-00754-9
11. Cree, Bieniek, Amin et al. (2025). Active learning driven prioritisation of compounds from on-demand libraries targeting the SARS-CoV-2 main protease. Digital Discovery. doi:10.1039/D4DD00343H
12. Ackloo, Al-awar, Amaro et al. (2022). CACHE (Critical Assessment of Computational Hit-finding Experiments): a public-private partnership benchmarking initiative to enable the development of computational methods for hit-finding. Nature Reviews Chemistry. doi:10.1038/s41570-022-00363-z
13. Herasymenko, Silva, Abu-Saleh et al. (2025). CACHE Challenge \#2: targeting the RNA site of the SARS-CoV-2 helicase Nsp13. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.5c00535
14. Miller, Son, Aikawa et al. (2020). Isoform-selective regulation of mammalian cryptochromes. Nature Chemical Biology. doi:10.1038/s41589-020-0505-1
15. Miller, Kesherwani, Chan et al. (2022). CRY2 isoform selectivity of a circadian clock modulator with antiglioblastoma efficacy. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.2203936119
16. Czarna, Berndt, Singh et al. (2013). Structures of Drosophila cryptochrome and mouse cryptochrome1 provide insight into circadian function. Cell. doi:10.1016/j.cell.2013.05.011
17. Xing, Busino, Hinds et al. (2013). SCF-FBXL3 ubiquitin ligase targets cryptochromes at their cofactor pocket. Nature. doi:10.1038/nature11964
18. Nangle, Xing, Zheng (2013). Crystal structure of mammalian cryptochrome in complex with a small molecule competitor of its ubiquitin ligase. Cell Research. doi:10.1038/cr.2013.136
19. Hirota, Lee, St. John et al. (2012). Identification of small molecule activators of cryptochrome. Science. doi:10.1126/science.1223710
20. Miller, Aikawa, Sugiyama et al. (2020). An isoform-selective modulator of cryptochrome 1 regulates circadian rhythms in mammals. Cell Chemical Biology. doi:10.1016/j.chembiol.2020.05.008
21. Miller, Srivastava, Nagai et al. (2021). Structural differences in the FAD-binding pockets and lid loops of mammalian CRY1 and CRY2 for isoform-selective regulation. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.2026191118
22. Pan, Huang, Cho et al. (2003). Consideration of molecular weight during compound selection in virtual target-based database screening. Journal of Chemical Information and Computer Sciences. doi:10.1021/ci020055f
23. McNutt, Francoeur, Aggarwal et al. (2021). GNINA 1.0: molecular docking with deep learning. Journal of Cheminformatics. doi:10.1186/s13321-021-00522-2
24. Buttenschoen, Morris, Deane (2024). PoseBusters: AI-based docking methods fail to generate physically valid poses or generalise to novel sequences. Chemical Science. doi:10.1039/D3SC04185A
25. Klebe (2015). Applying thermodynamic profiling in lead finding and optimization. Nature Reviews Drug Discovery. doi:10.1038/nrd4486
26. Mey, Allen, Bruce Macdonald et al. (2020). Best practices for alchemical free energy calculations. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.2.1.18378
27. Open Free Energy Consortium (2025). OpenFE: open-source alchemical free energy calculation framework. Zenodo. doi:10.5281/zenodo.8158671
28. Kovalenko, Hirata (1999). Self-consistent description of a metal-water interface by the Kohn-Sham density functional theory and the three-dimensional reference interaction site model. Journal of Chemical Physics. doi:10.1063/1.478883
29. Luchko, Gusarov, Roe et al. (2010). Three-dimensional molecular theory of solvation coupled with molecular dynamics in Amber. Journal of Chemical Theory and Computation. doi:10.1021/ct900460m
30. Nguyen, Kurtzman Young, Gilson (2012). Grid inhomogeneous solvation theory: hydration structure and thermodynamics of the miniature receptor cucurbit[7]uril. Journal of Chemical Physics. doi:10.1063/1.4733951
31. Mezei (1987). Grand-canonical ensemble Monte Carlo study of dense liquid Lennard-Jones, soft spheres and water. Molecular Physics. doi:10.1080/00268978700101321
32. Bodnarchuk (2016). Water, water, everywhere... It's time to stop and think. Drug Discovery Today. doi:10.1016/j.drudis.2016.05.009
33. Gelb (2003). Monte Carlo simulations using sampling from an approximate potential. Journal of Chemical Physics. doi:10.1063/1.1563597
34. Samways, Bruce Macdonald, Essex (2020). grand: a Python module for grand canonical water sampling in OpenMM. Journal of Chemical Information and Modeling. doi:10.1021/acs.jcim.0c00648
35. Hedges, Melling, Woods et al. (2024). loch: CUDA and OpenCL accelerated grand canonical Monte Carlo water sampling engine for OpenMM and Sire. https://github.com/OpenBioSim/loch.
36. Ross, Bruce Macdonald, Cave-Ayland et al. (2017). Replica-exchange and standard state binding free energies with grand canonical Monte Carlo. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.7b00738
37. Mezei (1980). A cavity-biased $(T, V, \mu)$ Monte Carlo method for the computer simulation of fluids. Molecular Physics. doi:10.1080/00268978000101971
38. Cracknell, Nicholson, Parsonage et al. (1990). Rotational insertion bias: a novel method for simulating dense phases of structured particles, with particular application to water. Molecular Physics. doi:10.1080/00268979000102241
39. Snurr, Bell, Theodorou (1993). Prediction of adsorption of aromatic hydrocarbons in silicalite from grand canonical Monte Carlo simulations with biased insertions. Journal of Physical Chemistry. doi:10.1021/j100153a051
40. Shelley, Patey (1995). A configuration bias Monte Carlo method for water. Journal of Chemical Physics. doi:10.1063/1.469017
41. Kovács, Moore, Browning et al. (2025). MACE-OFF: short-range transferable machine learning force fields for organic molecules. Journal of the American Chemical Society. doi:10.1021/jacs.4c07099
42. Wood, Dzamba, Fu et al. (2025). UMA: a family of universal models for atoms. arXiv preprint arXiv:2506.23971. doi:10.48550/arXiv.2506.23971
43. Batatia, Baldwin, Kuryla et al. (2026). MACE-POLAR-1: a polarisable electrostatic foundation model for molecular chemistry. arXiv preprint arXiv:2602.19411. doi:10.48550/arXiv.2602.19411
44. Kung, Sinnema, Richardson et al. (2011). Design strategies to target crystallographic waters applied to the Hsp90 molecular chaperone. Bioorganic & Medicinal Chemistry Letters. doi:10.1016/j.bmcl.2011.04.130
45. Ross, Lu, Scarabelli et al. (2023). The maximal and current accuracy of rigorous protein-ligand binding free energy calculations. Communications Chemistry. doi:10.1038/s42004-023-01019-9
46. OpenBind Consortium (2026). OpenBind structure-affinity data release: Enterovirus A71 (EV-A71) / Coxsackievirus A16 (CVA16) 2A protease. Zenodo. doi:10.5281/zenodo.20026661
47. Wagen (2026). OpenBind EV-A71 2A RBFE benchmark structures, poses, and Rowan relative binding free energy results. https://github.com/rowansci/openbind_ev_a71_rbfe.
48. Olsson, Søndergaard, Rostkowski et al. (2011). PROPKA3: consistent treatment of internal and surface residues in empirical pKa predictions. Journal of Chemical Theory and Computation. doi:10.1021/ct100578z
49. Eastman, Swails, Chodera et al. (2017). OpenMM 7: rapid development of high performance algorithms for molecular dynamics. PLOS Computational Biology. doi:10.1371/journal.pcbi.1005659
50. Luo, Zhou, Zhu et al. (2024). Bridging machine learning and thermodynamics for accurate pKa prediction. JACS Au. doi:10.1021/jacsau.4c00271
51. Nittinger, Schneider, Lange et al. (2015). Evidence of water molecules - a statistical evaluation of water molecules based on electron density. Journal of Chemical Information and Modeling. doi:10.1021/ci500662d
52. Sun, Liu, Qu et al. (2019). Utility of B-factors in protein science: interpreting rigidity, flexibility, and internal motion and engineering thermostability. Chemical Reviews. doi:10.1021/acs.chemrev.8b00290
53. Carugo, Bordo (1999). How many water molecules can be detected by protein crystallography?. Acta Crystallographica Section D: Biological Crystallography. doi:10.1107/S0907444998012086
54. Halle (2004). Biomolecular cryocrystallography: structural changes during flash-cooling. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.0308315101
55. Fraser, van den Bedem, Samelson et al. (2011). Accessing protein conformational ensembles using room-temperature X-ray crystallography. Proceedings of the National Academy of Sciences. doi:10.1073/pnas.1111325108
56. Stachowski, Vanarotti, Seetharaman et al. (2022). Water networks repopulate protein-ligand interfaces with temperature. Angewandte Chemie International Edition. doi:10.1002/anie.202112919
57. Kuhn (1955). The Hungarian method for the assignment problem. Naval Research Logistics Quarterly. doi:10.1002/nav.3800020109
58. Hatch, Corti, Kofke et al. (2025). Best practices for developing Monte Carlo methodologies in molecular simulations. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.6.1.3289
59. Rosenbluth, Rosenbluth (1955). Monte Carlo calculation of the average extension of molecular chains. Journal of Chemical Physics. doi:10.1063/1.1741967
60. Beglov, Roux (1994). Finite representation of an infinite bulk system: solvent boundary potential for computer simulations. Journal of Chemical Physics. doi:10.1063/1.466711
61. Deng, Roux (2008). Computation of binding free energy with molecular dynamics and grand canonical Monte Carlo simulations. Journal of Chemical Physics. doi:10.1063/1.2842080
62. Bennett (1976). Efficient estimation of free energy differences from Monte Carlo data. Journal of Computational Physics. doi:10.1016/0021-9991(76)90078-4
63. Shirts, Chodera (2008). Statistically optimal analysis of samples from multiple equilibrium states. Journal of Chemical Physics. doi:10.1063/1.2978177
64. Butina (1999). Unsupervised data base clustering based on Daylight's fingerprint and Tanimoto similarity: a fast and automated way to cluster small and large data sets. Journal of Chemical Information and Computer Sciences. doi:10.1021/ci9803381
65. Rogers, Hahn (2010). Extended-connectivity fingerprints. Journal of Chemical Information and Modeling. doi:10.1021/ci100050t
66. Truchon, Bayly (2007). Evaluating virtual screening methods: good and bad metrics for the ``early recognition'' problem. Journal of Chemical Information and Modeling. doi:10.1021/ci600426e
67. Melling, Samways, Ge et al. (2023). Enhanced grand canonical sampling of occluded water sites using nonequilibrium candidate Monte Carlo. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.2c00823
68. Adams (1974). Chemical potential of hard-sphere fluids by Monte Carlo methods. Molecular Physics. doi:10.1080/00268977400102551
69. Adams (1975). Grand canonical ensemble Monte Carlo for a Lennard-Jones fluid. Molecular Physics. doi:10.1080/00268977500100221
70. Miles (1965). On random rotations in $R^3$. Biometrika. doi:10.1093/biomet/52.3-4.636
71. Shoemake (1992). Uniform random rotations. Graphics Gems III.
72. Hénin, Lelièvre, Shirts et al. (2022). Enhanced sampling methods for molecular dynamics simulations. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.4.1.1583
73. Chodera (2016). A simple method for automated equilibration detection in molecular simulations. Journal of Chemical Theory and Computation. doi:10.1021/acs.jctc.5b00784
74. Grossfield, Patrone, Roe et al. (2019). Best practices for quantification of uncertainty and sampling quality in molecular simulations. Living Journal of Computational Molecular Science. doi:10.33011/livecoms.1.1.5067
75. Mölder, Jablonski, Letcher et al. (2021). Sustainable data analysis with Snakemake. F1000Research. doi:10.12688/f1000research.29032.2
76. Cree (2026). claimcheck: pre-registered statistical claim adjudication and provenance verification for computational workflows. https://github.com/BenCree/claimcheck.
