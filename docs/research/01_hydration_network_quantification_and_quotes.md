# Quantifying Hydration Networks Beyond Binary Occupancy: Literature, Formulations, Experimental Data & Verbatim Quotes

Single-site marginal occupancy $\langle s_i \rangle \in [0, 1]$ is a **one-body spatial projection**: it averages away water–water cooperativity, mutually exclusive site hopping, hydrogen-bond wire connectivity, cyclic polygon cohesion, dipole frustration, and exchange kinetics. Across the 192-run EV-A71 Loch GCMC dataset (`ev71_gcmc_validation_data/`), 6-replica mean occupancy profiles correlate at median $r = 0.917$ across ligands while single-run whole-pocket occupancy RMSE separates different ligands from same-ligand replicas only $54.7\%$ of the time — a direct symptom of compressing a relational, cooperative H-bond network into independent binary scalars.

---

## 1. Taxonomy of Relational & Dynamic Hydration-Network Descriptors (and GCMC Compatibility)

Because Grand Canonical Monte Carlo (`Loch`, `grand`) inserts and deletes waters stochastically, water indices do not trace continuous Newtonian trajectories across MC steps. Methods therefore divide into **(A) Equilibrium Ensemble Relational/Topological Metrics** (100% rigorous directly on GCMC frames) and **(B) Kinetic/Flux Metrics** (requiring short post-GCMC fixed-$N$ MD bursts).

| Family | Key Observables | Works Directly on GCMC Frames? | Captures Cooperativity / Connectivity? | Captures Kinetics ($\tau_{\mathrm{res}}$)? | Representative Tools / Papers |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **1. Cooperative & Info-Theoretic Site Networks** | Signed co-occupancy $C_{ij}$, Mutual Information $I(s_i;s_j)$, 3-body Interaction Information $I_{ijk}$, GCI $\Delta G^\circ_{\mathrm{coop}}$ | **Yes** (uses existing `occupied` array in `*-frame-site-series.npz`!) | **Yes** (separates cooperative pairs $C_{ij}>0$ from hopping sub-sites $C_{ij}<0$) | No | Ross et al. (*JACS* 2015; *JCTC* 2017); McClendon et al. (*JCTC* 2009); LeVine & Weinstein `NbIT` (*PLoS CB* 2014) |
| **2. Relational H-Bond Graphs & Centrality** | Ensemble H-bond adjacency $A_{uv}$, $k$-water shortest paths, connected-component size, water **betweenness / eigenvector centrality** | **Yes** (frame-by-frame on ghost-masked `*-raw.dcd`) | **Yes** (identifies "keystone" hub waters & multi-water wires) | No | `Bridge` / `Bridge2` / `CGraphs` (Siemers, Lazaratos & Bondar *JCTC* 2019; *JCIM* 2021); `ProLIF` (*J. Cheminform.* 2021) |
| **3. Topological Water Networks (`TWN`) & Persistent Homology** | Chordless 3/4/5/6-membered H-bond rings (`R3–R6`), Betti-0 ($\beta_0$) & Betti-1 ($\beta_1$ cycle persistence barcodes) | **Yes** (completely coordinate-label-free; immune to $1.4\text{ \AA}$ cutoff artifacts!) | **Yes** (quantifies polygonal "water hoods" & apolar cavity rings) | No | `TWN` / `TWN-FG` (Jang, Choi, Cho, Kang 2016–2026); Krimmer & Klebe (*JMC* 2016); Xia & Wei (*IJNMBE* 2014) |
| **4. Energetic & Orientational Frustration (`IST`/`GIST`/`SSTMap`)** | Pairwise water–water energy $E_{\mathrm{ww}}(i,j)$, solute–water $E_{\mathrm{sw}}(i)$, dipole order $|\langle \hat{\mu}_i\rangle|$, tetrahedrality $q_{\mathrm{tet}}$ | **Orientational/H-bond stats: Yes**; full `GIST` entropy prefers fixed-$N$ NVT | **Partial–Strong** (separates enthalpy-stabilized bridges from frustrated cavity waters) | No | `WaterMap` (*JACS* 2008); `GIST` / `GIST-GPU` (Gilson, Kurtzman, Liedl *JCP* 2012; *JCTC* 2019); `SSTMap` (*JCTC* 2018) |
| **5. Kinetic Exchange & Hydration MSMs** | Survival function $C_i(t)$, residence time $\tau_{\mathrm{res}}$, transition matrix $T_{ij}(\tau)$, Transition Path Theory flux | **No** (requires post-GCMC ghost-free `NVT`/`NPT` MD from medoid restart) | **Yes** (dynamic gating & exchange pathways) | **Yes** | Halle (*Phil. Trans. R. Soc. B* 2004); Denisov et al. (*Nat. Struct. Biol.* 1996); Laage & Hynes (*Science* 2006) |

---

## 2. Mathematical Formulations Ready to Implement on `csbrt` Outputs

Given per-frame binary site occupancies $s_i(t) \in \{0,1\}$ ($t = 1,\dots,T$; already stored as `occupied` in `*-frame-site-series.npz`) and ghost-masked frame coordinates:

1. **Signed Pairwise Co-Occupancy & Frustration/Cooperativity Matrix:**
   $$C_{ij} = \langle s_i s_j \rangle - \langle s_i \rangle \langle s_j \rangle, \qquad \phi_{ij} = \frac{C_{ij}}{\sqrt{\langle s_i\rangle(1-\langle s_i\rangle)\langle s_j\rangle(1-\langle s_j\rangle)}}$$
   - $\phi_{ij} > 0$: **Cooperative co-hydration** (waters enter/exit together as a stabilized H-bonded motif).
   - $\phi_{ij} < 0$ at $d_{ij} < 2.0\text{ \AA}$: **Label-splitting / positional hopping** (a single physical water oscillating between adjacent catalog coordinates, automatically diagnosing the `HS012`/`HS030` artifact!).
   - $\phi_{ij} < 0$ at $d_{ij} > 2.8\text{ \AA}$: **Allosteric wet/dry switch** (coupled to side-chain or ligand conformer toggling).

2. **Mutual Information ($I_{ij}$) & 3-Body Interaction Information ($I_{ijk}$):**
   $$I(s_i; s_j) = \sum_{a \in \{0,1\}} \sum_{b \in \{0,1\}} P(s_i=a, s_j=b) \ln \frac{P(s_i=a, s_j=b)}{P(s_i=a)P(s_j=b)}$$
   $$I(s_i; s_j; s_k) = I(s_i; s_j) - I(s_i; s_j \mid s_k)$$
   Unlike linear correlation, $I(s_i; s_j) \ge 0$ captures both positive cooperativity and mutually exclusive switching on a single information scale (in nats or bits), while negative $I(s_i; s_j; s_k) < 0$ flags **synergistic 3-body water bridges** (e.g., water $k$ locking waters $i$ and $j$ together).

3. **Time-Resolved Relational H-Bond Graph & Keystone Centrality:**
   At each frame $t$, construct $G_t = (V_t, E_t)$ where $V_t = V_{\mathrm{prot}} \cup V_{\mathrm{lig}} \cup V_{\mathrm{wat}}^{\mathrm{live}}(t)$ and $(u, v) \in E_t$ iff $r_{\mathrm{DA}} \le 3.5\text{ \AA}$ and $\angle\mathrm{D\text{-}H\cdots A} \ge 150^\circ$ (with explicit donor/acceptor typing from AMBER topology bonds/charges). Compute:
   - **$k$-water shortest-path persistence** $P_{\mathrm{wire}}^{(k)}(r, \ell)$: fraction of frames in which pocket residue $r$ and ligand group $\ell$ are connected by a minimal H-bond path of exactly $k \in \{1, 2, 3\}$ waters.
   - **Interface Betweenness Centrality** of hydration site $i$:
     $$B_i = \frac{1}{T} \sum_{t=1}^{T} \sum_{r \in V_{\mathrm{prot}}} \sum_{\ell \in V_{\mathrm{lig}}} \frac{\sigma_{r\ell}(w_i(t) \mid G_t)}{\sigma_{r\ell}(G_t)}$$
     where $\sigma_{r\ell}(G_t)$ is the number of shortest H-bond paths between residue $r$ and ligand moiety $\ell$ in frame $t$, and $\sigma_{r\ell}(w_i(t) \mid G_t)$ is the number passing through the water assigned to site $i$. High $B_i$ pinpoints **load-bearing keystone waters** even at intermediate occupancy.

4. **Topological Water Network (`TWN`) Ring Spectrum & Dipole Locking:**
   - **Chordless H-bond ring vector** $\mathbf{R} = (\langle n_{R3}\rangle, \langle n_{R4}\rangle, \langle n_{R5}\rangle, \langle n_{R6}\rangle)$ over the water + polar-pocket subgraph $G_t$.
   - **Dipole orientational order parameter** per site $i$: $M_i = \left\| \frac{1}{N_i} \sum_{t: s_i(t)=1} \hat{\boldsymbol{\mu}}_{w_i(t)} \right\| \in [0, 1]$, where $\hat{\boldsymbol{\mu}}$ is the unit HOH bisector vector in the receptor-aligned frame ($M_i \to 1$: enthalpically locked structural bridge; $M_i \to 0$: entropically free or frustrated water).

---

## 3. Experimental Benchmarks & Verified Verbatim Quotes from the Literature

> **Attribution Standard:** Passages formatted as blockquotes (`> "..."`) are **exact word-for-word verbatim excerpts** verified against PubMed / PMC / publisher records. Quantitative experimental tables and multi-panel figures are reported in **`[Quantitative Summary]`** blocks with exact PDB IDs, DOIs, and PMIDs.

---

### 3.1 Non-Contacting Mutations & Temperature-Sensitive Water Networks (SiaP & Hsp90)

#### A. Darby et al. (*J. Am. Chem. Soc.* 2019) — 1,400-Fold Affinity Loss from Pure Water-Network Perturbation
* **Citation:** Darby, J. F.; Hopkins, A. P.; Shimizu, S.; Roberts, S. M.; Brannigan, J. A.; Turkenburg, J. P.; Thomas, G. H.; Hubbard, R. E.; Fischer, M. Water Networks Can Determine the Affinity of Ligand Binding to Proteins. *J. Am. Chem. Soc.* **2019**, *141* (40), 15818–15826. DOI: `10.1021/jacs.9b06275` | PMID: `31518125`.
* **`[Quantitative Summary]` Experimental ITC + Cryo/Room-Temperature X-Ray Data:**
  * **System:** *Haemophilus influenzae* sialic acid-binding protein **SiaP** binding sialic acid (**Neu5Ac**, **Neu5Gc**, **KDN**). Mutation **A11N** makes **zero direct contact** with the ligand and leaves protein backbone and ligand pose unchanged, perturbing only the surrounding pocket water network.
  * **ITC at 298 K (Neu5Ac):**
    * **SiaP WT:** $K_D = 0.030\ \mu\text{M}$ ($30\text{ nM}$); $\Delta G = -10.3\text{ kcal/mol}$; $\Delta H = -21.5\text{ kcal/mol}$; $-T\Delta S = +11.2\text{ kcal/mol}$.
    * **SiaP A11N:** $K_D = 42\ \mu\text{M}$ (**~1,400-fold affinity loss**); $\Delta G = -5.9\text{ kcal/mol}$; $\Delta H = -9.1\text{ kcal/mol}$; $-T\Delta S = +3.2\text{ kcal/mol}$.
    * **Net Water-Network Perturbation ($\text{A11N} - \text{WT}$):** $\Delta\Delta G = +4.4\text{ kcal/mol}$, driven by a **$\Delta\Delta H = +12.4\text{ kcal/mol}$ enthalpic collapse** partially offset by $-T\Delta\Delta S = -8.0\text{ kcal/mol}$.
  * **PDB Structures:** Room-temperature X-ray **`6H75`** (A11N, 1.45 Å) & **`6H76`** (WT); cryogenic X-ray **`2XA5`** (A11N, 1.09 Å), **`2WYK`**, **`2WX9`**, **`2WYP`**, **`2V4C`**.
  * **Why Binary Occupancy Fails Here:** Water sites remain crystallographically occupied in both WT and A11N; the $+12.4\text{ kcal/mol}$ enthalpic loss arises from altered H-bond network cooperativity and normalized atomic displacement ($B_{\mathrm{norm}}$) shifts across the coupled water cluster.

#### B. Stachowski et al. (*Angew. Chem. Int. Ed.* 2022) & Huck et al. (*Proteins* 2019) — Hsp90 Interface Water Networks
* **Citations:**
  1. Stachowski, T. R.; Vanarotti, M.; Seetharaman, J.; Lopez, K.; Fischer, M. Water Networks Repopulate Protein–Ligand Interfaces with Temperature. *Angew. Chem. Int. Ed.* **2022**, *61* (31), e202112919. DOI: `10.1002/anie.202112919` | PMID: `35648650`.
  2. Huck, J. D.; Que, N. L. S.; Sharma, S.; Taldone, T.; Chiosis, G.; Gewirth, D. T. Structures of Hsp90α and Hsp90β bound to a purine-scaffold inhibitor reveal an exploitable residue for drug selectivity. *Proteins* **2019**, *87* (10), 869–877. DOI: `10.1002/prot.25750` | PMID: `31141217` | PMCID: `PMC6718336`.
* **Verified Verbatim Abstract — Stachowski et al. 2022 (`PMID: 35648650`):**
  > "High-resolution crystal structures highlight the importance of water networks in protein-ligand interactions. However, as these are typically determined at cryogenic temperature, resulting insights may be structurally precise but not biologically accurate. By collecting 10 matched room-temperature and cryogenic datasets of the biomedical target Hsp90α, we identified changes in water networks that impact protein conformations at the ligand binding interface. Water repositioning with temperature repopulates protein ensembles and ligand interactions. We introduce Flipper conformational barcodes to identify temperature-sensitive regions in electron density maps. This revealed that temperature-responsive states coincide with ligand-responsive regions and capture unique binding signatures that disappear upon cryo-cooling. Our results have implications for discovering Hsp90 selective ligands, and, more generally, for the utility of hidden protein and water conformations in drug discovery."
* **`[Quantitative Summary]` Hsp90 PDBs & `S52A` Water-Network ITC:**
  * **10 Matched Cryo/RT Hsp90α Datasets:** `7S8Y`, `7S8Z`, `7S90`, `7S95`, `7S98`, `7S99`, `7S9F`, `7S9G`, `7S9H`, `7S9I`.
  * **Hsp90α `S52A` Isoform Water-Anchor Perturbation (`PU-11-trans`, PDBs `6N8X`, `6N8Y`, `6OLX`):** Severing the Ser52 hydroxyl anchor to the conserved 4-water pocket cluster (`Leu48`, `Asn51`, `Ser52`, `Asp93`, `Gly97`) shifts $K_D$ from **$2.0 \pm 0.14\ \mu\text{M}$** (Hsp90α WT) to **$4.15 \pm 0.03\ \mu\text{M}$** (Hsp90α `S52A`: $\Delta G = -7.35 \pm 0.38\text{ kcal/mol}$, $\Delta H = -11.50 \pm 0.19\text{ kcal/mol}$, $-T\Delta S = +4.16 \pm 0.19\text{ kcal/mol}$), quantitatively reproducing Hsp90β (`Ala47`, $K_D = 4.2 \pm 0.74\ \mu\text{M}$).

---

### 3.2 Polygonal Surface Water Networks ("Water Hoods"): Klebe Group Thermolysin Series

#### A. Krimmer et al. (*J. Med. Chem.* 2016) & Betz et al. (*J. Chem. Inf. Model.* 2016)
* **Citations:**
  1. Krimmer, S. G.; Cramer, J.; Betz, M.; Fridh, V.; Karlsson, R.; Heine, A.; Klebe, G. Rational Design of Thermodynamic and Kinetic Binding Profiles by Optimizing Surface Water Networks Coating Protein-Bound Ligands. *J. Med. Chem.* **2016**, *59* (23), 10530–10548. DOI: `10.1021/acs.jmedchem.6b00998` | PMID: `27933956`.
  2. Betz, M.; Wulsdorf, T.; Krimmer, S. G.; Klebe, G. Impact of Surface Water Layers on Protein–Ligand Binding: How Well Are Experimental Data Reproduced by Molecular Dynamics Simulations in a Thermolysin Test Case? *J. Chem. Inf. Model.* **2016**, *56* (1), 223–233. DOI: `10.1021/acs.jcim.5b00621` | PMID: `26691064`.
* **Verified Verbatim Excerpt — Krimmer et al. 2016 (`PMID: 27933956`):**
  > "A previously studied congeneric series of thermolysin inhibitors addressing the solvent-accessible S2′ pocket with different hydrophobic substituents showed modulations of the surface water layers coating the protein-bound inhibitors. Increasing stabilization of water molecules resulted in an enthalpically more favorable binding signature, overall enhancing affinity. Based on this observation, we optimized the series by designing tailored P2′ substituents to improve and further stabilize the surface water network. MD simulations were applied to predict the putative water pattern around the bound ligands. The calculated spatial distribution functions of the water oxygen atoms reveal distinct hydration sites, whose occupancies correlate well with the thermodynamic profile."
* **Verified Verbatim Abstract — Betz et al. 2016 (`PMID: 26691064`):**
  > "Drug binding involves changes of the local water structure around proteins including water rearrangements across surface-solvation layers around protein and ligand portions exposed to the newly formed complex surface. For a series of thermolysin-binding phosphonamidates, we discovered that variations of the partly exposed P2'-substituents modulate binding affinity up to 10 kJ mol(-1) with even larger enthalpy/entropy partitioning of the binding signature. The observed profiles cannot be completely explained by desolvation effects. Instead, the quality and completeness of the surface water network wrapping around the formed complexes provide an explanation for the observed structure-activity relationship. We used molecular dynamics to compute surface water networks and predict solvation sites around the complexes. A fairly good correspondence with experimental difference electron densities in high-resolution crystal structures is achieved; in detail some problems with the potentials were discovered. Charge-assisted contacts to waters appeared as exaggerated by AMBER, and stabilizing contributions of water-to-methyl contacts were underestimated."
* **`[Quantitative Summary]` X-Ray, ITC, & SPR Kinetic Benchmarks:**
  * **Ultra-High-Resolution PDBs (1.12–1.38 Å across GOL/PEG400/MPD cryoprotectants):** `5JT9` (1.26 Å), `5JS3` (1.16 Å), `5L8P` (1.29 Å), `5JXN` (1.38 Å), `5JVI` (1.12 Å), `5L41` (1.25 Å), `5JSS` (1.19 Å), `5L3U` (1.23 Å), plus `4MTW`, `4MXJ`, `4MZN`, `4N66`.
  * **Thermodynamic & Kinetic Effect of Polygonal Water Rings:** Optimizing apolar $P_2'$ groups to template a contiguous **"water hood" of fused 5-, 6-, 7-, and 8-membered H-bonded water polygons** enhanced affinity **up to 50-fold** ($\Delta\Delta G \approx -8.7\text{ kJ/mol} = -2.1\text{ kcal/mol}$; lead `JC114` $\Delta G^\circ = -34.9\text{ kJ/mol}$, $\Delta H^\circ = -41.4\text{ kJ/mol}$, $-T\Delta S^\circ = +6.5\text{ kJ/mol}$), with $\Delta\Delta H$ spanning **$15.8\text{ kJ/mol}$** ($3.8\text{ kcal/mol}$) across congeners, **and slowed SPR dissociation rate $k_{\mathrm{off}}$** (prolonging drug residence time $\tau = 1/k_{\mathrm{off}}$).

---

### 3.3 Decoupling Equilibrium Occupancy from Exchange Kinetics: NMRD & NOE Benchmarks

#### A. Halle (*Phil. Trans. R. Soc. Lond. B* 2004), Denisov et al. (*Nat. Struct. Biol.* 1996), & Otting et al. (*Science* 1991)
* **Citations:**
  1. Halle, B. Protein hydration dynamics in solution: a critical survey. *Phil. Trans. R. Soc. Lond. B Biol. Sci.* **2004**, *359* (1448), 1207–1223. DOI: `10.1098/rstb.2004.1499` | PMID: `15306377` | PMCID: `PMC1693401`.
  2. Denisov, V. P.; Peters, J.; Hörlein, H. D.; Halle, B. Using buried water molecules to explore the energy landscape of proteins. *Nat. Struct. Biol.* **1996**, *3* (6), 505–509. DOI: `10.1038/nsb0696-505` | PMID: `8646535` (with Denisov et al., *Biochemistry* **1995**, *34*, 9046–9051, PMID: `7542475`).
  3. Otting, G.; Liepinsh, E.; Wüthrich, K. Protein hydration in aqueous solution. *Science* **1991**, *254* (5034), 974–980. DOI: `10.1126/science.1948083` | PMID: `1948083`.
* **Verified Verbatim Excerpt — Denisov et al. 1996 (`PMID: 8646535`):**
  > "Buried water molecules constitute a highly conserved, integral part of nearly all known protein structures. Such water molecules exchange with external solvent as a result of protein conformational fluctuations. We report here the results of water 17O and 2H magnetic relaxation dispersion measurements on wild-type and mutant bovine pancreatic trypsin inhibitor (BPTI) in aqueous solution at 4–80 °C. These data lead to the first determination of the exchange rate of a water molecule buried in a protein. The strong temperature dependence of this rate is ascribed to large-scale conformational fluctuations in an energy landscape with a statistical ruggedness of approximately 10 kJ mol-1."
* **`[Quantitative Summary]` 7-Order-of-Magnitude Residence-Time Span at Identical Occupancy ($p_{\mathrm{eq}} \approx 1.0$):**
  * In BPTI (`5PTI`), `W122`, the 3-water pore triad `W111–W113`, and ordered surface crystal waters all exhibit **crystallographic occupancy $\approx 1.0$**, yet $^{17}\text{O}/^{2}\text{H}$ MRD and NOESY reveal:
    * **Ordered surface crystal waters:** $\tau_{\mathrm{res}} \approx 10\text{–}50\text{ ps}$ (~$2.0\times$ bulk water; governed by surface topography, not deep $\Delta G$).
    * **Internal H-bonded 3-water chain `W111–W113`:** $\tau_{\mathrm{res}} = 15\text{ ns}\text{–}1\ \mu\text{s}$.
    * **Isolated buried `W122` (near Cys14–Cys38):** $\tau_{\mathrm{res}} = 170 \pm 20\ \mu\text{s}$ at 300 K (gated by protein breathing across $\Delta G^\ddagger$, ruggedness $\approx 10\text{ kJ/mol}$).

---

### 3.4 Graph H-Bond Algorithms (`Bridge`/`Bridge2`), Grid Water–Water Energy (`GIST`), & Topological Water Networks (`TWN`)

#### A. Siemers et al. (*J. Chem. Theory Comput.* 2019 & *J. Chem. Inf. Model.* 2021) — `Bridge` & `Bridge2`
* **Citations:**
  1. Siemers, M.; Lazaratos, M.; Karathanou, K.; Guerra, F.; Brown, L. S.; Bondar, A.-N. Bridge: A Graph-Based Algorithm to Analyze Dynamic H-Bond Networks in Membrane Proteins. *J. Chem. Theory Comput.* **2019**, *15* (12), 6781–6798. DOI: `10.1021/acs.jctc.9b00697` | PMID: `31652399`.
  2. Siemers, M.; Bondar, A.-N. Interactive Interface for Graph-Based Analyses of Dynamic H-Bond Networks: Application to Spike Protein S. *J. Chem. Inf. Model.* **2021**, *61* (6), 2998–3014. DOI: `10.1021/acs.jcim.1c00306` | PMID: `34133162`.
* **Verified Verbatim Abstract Excerpt — Siemers et al. 2019 (`PMID: 31652399`):**
  > "We present here Bridge, an algorithm tailored for efficient analyses of hydrogen-bond networks in membrane transporter and receptor proteins. For channelrhodopsin, a membrane protein whose functioning involves proton-transfer reactions, Bridge identifies extensive networks of protein–water hydrogen bonds and an unanticipated network that can bridge transiently two proton donors across a distance of ~20 Å. Graphs of the protein hydrogen bonds reveal rapid propagation of structural changes within hydrogen-bond networks of mutant transporters and identify protein groups potentially important for the proton transfer activity."
* **`[Quantitative Summary]`:** $k$-d tree graph construction runs **~216$\times$ faster than MDAnalysis** (`0.0026 s/frame` on trimeric SARS-CoV-2 Spike `6VXX`/`6VYB`, tracking **12,368 multi-water bridges** up to 5 waters long alongside betweenness centrality and connected components).

#### B. Kraml et al. (*J. Chem. Theory Comput.* 2019) — `GIST` Water–Water Interaction Energy ($E_{\mathrm{ww}}$)
* **Citation:** Kraml, J.; Kamenik, A. S.; Waibl, F.; Schauperl, M.; Liedl, K. R. Solvation Free Energy as a Measure of Hydrophobicity: Application to Serine Protease Binding Interfaces. *J. Chem. Theory Comput.* **2019**, *15* (11), 5872–5882. DOI: `10.1021/acs.jctc.9b00742` | PMID: `31589427`.
* **`[Quantitative Summary]`:** Across 9 chymotrypsin-like serine proteases ($S_4$–$S_4'$ subpockets, PDBs `1DE7`, `3LU9`, `2ZGH`, `3TJV`), voxel-integrated $\Delta G_{\mathrm{GIST}} = \Delta E_{\mathrm{sw}} + \Delta E_{\mathrm{ww}} - T\Delta S_{\mathrm{trans}} - T\Delta S_{\mathrm{orient}}$ (referenced to bulk TIP3P $E_{\mathrm{ww}}^{\mathrm{bulk}} = -9.533\text{ kcal/mol/water}$) correlates at **$R = 0.88$** with subpocket hydrophobicity while capturing non-additive topographic water–water frustration.

#### C. Kang Group (2016–2026) — Topological Water Networks (`TWN` & `TWN-FG`)
* **Citations:**
  1. Jang, W. D.; Lee, M. H.; Kang, N. S. *J. Mol. Liq.* **2016**, *221*, 316–322. DOI: `10.1016/j.molliq.2016.06.013`.
  2. Lee, M. H.; Balupuri, A.; Jung, Y.-R.; Choi, S.; Lee, A.; Cho, Y. S.; Kang, N. S. *Molecules* **2018**, *23* (12), 3136. DOI: `10.3390/molecules23123136` | PMID: `30501110`.
  3. Jeoung, R. G.; Balupuri, A.; Lim, N.; Choi, S.; Kang, N. S. A novel approach for enhancing the potency of kinase inhibitors using topological water networks. *J. Cheminform.* **2026**, *18*, 60. DOI: `10.1186/s13321-026-01188-4` (`https://github.com/RgJeoung/TWN-FG`).
* **Verified Verbatim Abstract — Jeoung et al. 2026 (`DOI: 10.1186/s13321-026-01188-4`):**
  > "Optimizing the potency of kinase inhibitors remains a major challenge due to the structural conservation of kinase binding pockets. While several computational methods have been developed to address this issue, most overlook the crucial role of water molecules within the binding site. Our research aims to address this gap by examining topological water networks (TWNs) within the target protein. We identified specific TWN-derived patterns in kinase binding sites which align with known crystallographic kinase fragments... Here, we propose TWN-based fragment growing (TWN-FG) method that enhances kinase inhibitor potency by leveraging the topological characteristics of hydration networks. TWN-FG successfully explains structure–activity relationship (SAR) trends of known kinase inhibitors and has been applied to design and synthesize a potent mixed lineage kinase 1 (MLK1) inhibitor. The source code is available at https://github.com/RgJeoung/TWN-FG to support further research and application."
* **`[Quantitative Summary]`:** Classifies explicit pocket waters into 3-, 4-, 5-, and 6-membered H-bonded cyclic rings ($E_{\mathrm{pair}} \le -2.25\text{ kcal/mol}$). Across 26 kinases, `TWN` ring disparities between **IRAK4 (`2NRU`)** and off-targets **LYN (`3A4O`)** / **ITK (`1SM2`)** guided synthesis of an IRAK4 inhibitor with **$\mathrm{IC}_{50} = 187.5\text{ nM}$** (**12.7-fold selective over LYN**, **8.9-fold over ITK**), and `TWN-FG` yielded a **26 nM MLK1 (`3DTC`)** lead (`FG9d`).
