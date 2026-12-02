# Mammalian CRY1 Secondary Pocket & Serine Loop (`7DLI` / `5T5X` / `6OF7`) — Critical Loop Alert, Residue Map, Experimental Quotes & Loch GCMC/GCI Spec

---

## 1. Critical Structural Alert: Unmodelled Serine Loop (`WFAGSSN`) Break & Immediate `7dli.cif` Chain C Remedy

1. **The Missing Loop Bug in `recfinal_7dli_water*.pdb`:**
   - `1_analyze_gap.py` and `3_graft_loop.py` only inspected residues `385–406` (grafting the FAD lid loop `FFQQFF` as `395A–395F`) and missed an upstream **7-residue crystallographic chain break** between **`PRO B 37` (canonical `Pro39`)** and **`VAL B 38` (canonical `Val47`)**, where **`Trp40-Phe41-Ala42-Gly43-Ser44-Ser45-Asn46` (`WFAGSSN`)** — the core of the **CRY1 Serine Loop** gating the Secondary Pocket — was absent and sequentially numbered over (`d(C37–N38) = 11.43 Å`, `d(Cα37–Cα38) = 11.30 Å`).
   - Because `37` and `38` carry consecutive numbers with no `TER` card, OpenMM minimization in `protein_prep/outputs/md/.../minimized.pdb` formed an **unphysical `1.34 Å` peptide bond directly across `11.43 Å`**, distorting the mouth of the Secondary Pocket.
2. **Immediate Remedy Already Inside `protein_prep/inputs/7dli.cif`:**
   - While the serine loop is disordered in `7dli.cif` Chains A and B, **the entire serine loop (`ASP 38 – VAL 47`, `DPWFAGSSN`) is crystallographically resolved in `7dli.cif` Chain C**!
   - Superposing `7dli.cif` Chain C onto `recfinal_7dli_water_loopmodelled.pdb` Chain B over 148 pocket-flanking `Cα` atoms gives **`RMSD = 0.534 Å`**, allowing exact crystallographic grafting of `W40–N46` as insertion codes `37A–37G` (or dual-loop OpenFold3/Boltz-2 co-modelling) before running Secondary-Pocket GCMC!

---

## 2. Literature Synthesis, Quantitative $K_D$ Benchmarks & Verified Verbatim Quotes

> **Why GCMC Hydration Discovery Here Is Novel:** Every published CRY small-molecule modulator (`KL001`, `KL101`, `KL201`, `TH301`, `SHP656`, `M47`, `M54`) binds the **FAD pocket**. No GCMC, GCI, WaterMap, or GIST thermodynamic hydration study of the **CRY1 Secondary Pocket** has been published to date, despite `CLOCK PAS-B Trp362` docking ($K_D = 65\text{ nM}$) and `CRY1 Exon 11` autoinhibition ($K_D = 4.8\ \mu\text{M}$) requiring water displacement/reorganization inside this Arg/Lys/Glu/Trp-lined cavity.

### 2.1 Discovery of the Secondary Pocket as the `CLOCK PAS-B` (`W362`) Docking Interface
* **Citation:** Michael, A. K. et al.; Partch, C. L. Formation of a repressive complex in the mammalian circadian clock is mediated by the secondary pocket of CRY1. *Proc. Natl. Acad. Sci. U.S.A.* **2017**, *114* (7), 1560–1565. DOI: `10.1073/pnas.1615310114` | PMID: `28143926` | PDB: `5T5X`.
* **Verified Verbatim Quotes:**
  > "Integrative modeling and solution X-ray scattering studies unambiguously position a key loop of the CLOCK PAS-B domain in the secondary pocket of CRY1, analogous to the antenna chromophore-binding pocket of photolyase."

  > "We found that the bulky aromatic sidechain of CLOCK W362 is buried within the secondary pocket, exhibiting some similarity to light-harvesting chromophores that dock into the analogous pocket in photolyase."
* **`[Quantitative Summary]`:** Mapped active secondary-pocket residues **`D38, P39, F41, R51, G106, R109, F257, E382, E383`**; point mutants **`CLOCK W362A`**, **`CRY1 R109Q`**, and **`CRY1 P39A`** disrupt ternary `CRY1:CLOCK:BMAL1` complex formation and circadian repression.

### 2.2 Evolutionary Hotspot & "7M" Isoform Swap
* **Citation:** Rosensweig, C. et al.; Green, C. B. An evolutionary hotspot defines functional differences between CRYPTOCHROMES. *Nat. Commun.* **2018**, *9*, 1138. DOI: `10.1038/s41467-018-03503-6` | PMID: `29556093`.
* **Verified Verbatim Quotes:**
  > "Here we report the identification of an ancestral secondary cofactor-binding pocket as an interface in repressive CRYs, mediating regulation through direct interaction with CLOCK and BMAL1."

  > "Single amino acid substitutions in CRY1 of the divergent residues at positions identified in the SCA (P39G, F41S, G106W) caused either weakly repressive, short period rescues (P39G), or arrhythmicity (F41S, G106W) (Fig. 4c, d)."
* **`[Quantitative Summary]`:** Defined the **7M** heptamutant swap (`G43↔A61`, `N46↔S64`, `E376↔S394`, `M378↔V396`, `K379↔R397`, `E382↔D400`, `W390↔F408`) interconverting CRY1 (strong repressor, long period) and CRY2 (weak repressor, short period).

### 2.3 Serine Loop Dynamics, Quantitative BLI $K_D$s & PER2 Remodeling (`6OF7`)
* **Citation:** Fribourgh, J. L. et al.; Tama, F.; Partch, C. L. Dynamics at the serine loop underlie differential affinity of cryptochromes for CLOCK:BMAL1 to control circadian timing. *eLife* **2020**, *9*, e55275. DOI: `10.7554/eLife.55275` | PMID: `32101164` | PDB: `6OF7`.
* **Verified Verbatim Quotes:**
  > "We discovered a dynamic serine-rich loop adjacent to the secondary pocket in the photolyase homology region (PHR) domain that regulates differential binding of cryptochromes to the PAS domain core of CLOCK:BMAL1."

  > "We found that the CRY1 PHR domain binds with a remarkably high affinity ($K_d$ $65 \pm 6$ nM), while CRY2 bound with approximately 20-fold lower affinity ($K_d$ $1.2 \pm 0.2$ µM)."
* **`[Quantitative Summary]` BLI Binding Benchmarks:**
  * **WT CRY1 PHR + CLOCK:BMAL1 PAS-AB:** $K_D = \mathbf{65 \pm 6\text{ nM}}$
  * **WT CRY2 PHR + CLOCK:BMAL1 PAS-AB:** $K_D = \mathbf{1.2 \pm 0.2\ \mu\text{M}}$
  * **CRY2 `2M` (`A61G/S64N` serine-loop swap) + CLOCK:BMAL1 PAS-AB:** $K_D = \mathbf{343.8 \pm 26.9\text{ nM}}$
  * **CRY2 `7M` + CLOCK:BMAL1 PAS-AB:** $K_D = \mathbf{130 \pm 12\text{ nM}}$
  * **CRY1 PHR + CLOCK `W362A`:BMAL1 PAS-AB:** $K_D = \mathbf{6.6 \pm 2.6\ \mu\text{M}}$ (~100-fold loss)
  * **CRY1:PER2 CBD / CRY2:PER2 CBD + CLOCK:BMAL1 PAS-AB:** $K_D = \mathbf{196 \pm 34\text{ nM}}$ / $\mathbf{604 \pm 29\text{ nM}}$
  * MD showed CRY1 `G43`/`N46` maintains an open disordered serine loop with transient **`N46–E382` H-bonds**, whereas CRY2 `A61`/`S64` forms a pocket-occluding short $\alpha$-helix.

### 2.4 Human DSPD `Exon 11` Autoinhibition & Allosteric `R293H` Pocket-Volume Control
* **Parico et al., *PNAS* 2020, 117, 17912–17920 (`10.1073/pnas.1920653117`, PMID `33106415`):**
  > "We performed an FP binding assay with fluorescently labeled CRY2 tail and PHR domain to find that the CRY2 tail binds to its PHR with an affinity similar to that of CRY1 (CRY2 tail KD = 7.53 ± 3.49 μM; CRY1 tail KD = 4.81 ± 0.95 μM) (Fig. 4E)."
  > "The Δ11 version of the hCRY1 tail interacts with about fourfold lower affinity, demonstrating that exon 11 plays an important role in binding the PHR domain (Fig. 1 B and C)."
* **Gül et al., *J. Biol. Chem.* 2020, 295, 17187 (`10.1074/jbc.RA120.014333`, PMID `33033100`):**
  > "Because the serine loop regulates the volume and access to the secondary pocket, we analyzed the volume of the secondary pocket using POVME 3.0 software. Analysis showed that simulations of p.Arg293His CRY1 sampled significantly smaller secondary pocket volume than WT CRY1 (Fig. 5C)."

---

## 3. Secondary-Pocket & Serine-Loop Residue Mapping Table (`recfinal_7dli_water_loopmodelled.pdb`)

Distances $d_{\mathrm{cent}}$ are from each residue's closest heavy atom to the Secondary-Pocket cavity centroid **`(-10.624, 5.300, -21.215)` Å**. Bracketed coordinates for `W40–N46` are Kabsch-mapped from `7dli.cif` **Chain C** (`RMSD = 0.534 Å`).

| Canonical mCRY1 / hCRY1 | mCRY2 Equiv. | `recfinal` (`Chain:Res resSeq`) | Closest Heavy Atom `(x, y, z)` & $d_{\mathrm{cent}}$ | Role & Mutagenesis / $K_D$ Phenotype |
| :--- | :--- | :--- | :--- | :--- |
| **R10** | R28 | `B:ARG 8` | `O (-6.167, 5.273, -15.589)` (`7.18 Å`) | Back-wall backbone H-bond acceptor to interior `HOH A:602` (`3.01 Å`) |
| **K11** | K29 | `B:LYS 9` | `CE (-9.344, 10.020, -18.183)` (`5.75 Å`) | Upper back-wall; salt-bridges `D101` (`ASP 92`) & H-bonds `HOH A:626` (`2.70 Å`); FBXL21 site |
| **Y35** | Y53 | `B:TYR 33` | `OH (-6.491, 1.281, -17.722)` (`6.74 Å`) | **Pocket-floor phenolic anchor**; H-bonds conserved floor water `HOH A:602` (`2.39 Å`) |
| **D38–P39** | D56–P57 | `B:ASP 36–PRO 37` | `P37.N (-9.767, -7.536, -20.744)` (`12.87 Å`) | Serine-loop N-hinge; **`P39A`** impairs CLOCK binding, **`P39G`** short period |
| **W40–F41** | W58–F59 | **MISSING** *(graft `37A–B`)* | `[Chain C F41.CZ: (-7.003, -5.956, -25.097)]` (`12.4 Å`) | Aromatic serine-loop gate; **`F41S`** causes **complete arrhythmicity** |
| **A42–G43** | A60–**A61** | **MISSING** *(graft `37C–D`)* | `[Chain C G43.CA: (-12.342, -6.732, -31.972)]` | **Isoform flexibility switch** (`CRY2 A61G/S64N` tightens $K_D$ `1.2 µM -> 344 nM`) |
| **S44–S45–N46** | S62–S63–**S64** | **MISSING** *(graft `37E–G`)* | `[Chain C N46.ND2: (-0.976, -6.067, -34.064)]` | **Loop apex**; forms gating **`N46–E382` / `S44–E382` H-bonds** across pocket mouth |
| **V47–G48** | V65–G66 | `B:VAL 38–GLY 39` | `V38.CG2 (-9.191, 1.227, -26.316)` (`6.68 Å`) | Serine-loop C-anchor (ordered by PER2 CBD in `6OF7`; near `HOH A:650`) |
| **R51** | R69 | `B:ARG 42` | `NH2 (-5.507, 4.985, -22.016)` (`5.19 Å`) | **$\alpha 2$ cationic right wall** projecting into cavity; `R51A` disrupts CLOCK docking |
| **W52** | W70 | `B:TRP 43` | `CH2 (-7.091, -2.187, -22.407)` (`8.36 Å`) | Aromatic lower-right wall flanking `HOH A:650/688/676` triad |
| **D101 / E103** | D119 / E121 | `B:ASP 92 / GLU 94` | `E94.OE1 (-12.830, 10.919, -20.433)` (`6.09 Å`) | Acidic upper-left pocket rim (`D101` coordinates `HOH A:626`) |
| **F105** | F123 | `B:PHE 96` | `CE2 (-17.029, 4.086, -22.054)` (`6.57 Å`) | Hydrophobic left wall contacting `CLOCK W362`; `N` H-bonds `HOH A:695` (`2.66 Å`) |
| **G106** | G124 | `B:GLY 97` | `N (-17.322, 8.174, -17.574)` (`8.15 Å`) | Steric pocket-openness gate; **`G106W`** plugs pocket & **abolishes CLOCK binding / rhythm** |
| **R109** | R127 | `B:ARG 100` | `NH1 (-13.549, 4.923, -15.818)` (`6.15 Å`) | **Signature basic left-wall anchor**; **`R109Q`** abolishes `CRY1:CLOCK:BMAL1` complex |
| **R256** | R274 | `B:ARG 247` | `NH2 (-8.288, 8.426, -23.119)` (`4.34 Å`) | **Closest heavy atom to centroid (`4.34 Å`)**; cationic pocket ceiling |
| **F257** | F275 | `B:PHE 248` | `CE2 (-2.862, 5.467, -21.593)` (`7.77 Å`) | **Aromatic right-upper wall**; `F257A` weakens CLOCK binding |
| **R293** | R311 | `B:ARG 284` | `NH2 (-5.083, 16.331, -17.693)` (`12.84 Å`) | **Allosteric relay hub** (`HOH A:670`–`D389`); **`R293H`** shrinks pocket volume |
| **E382** | **D400** | `B:GLU 373` | `OE2 (-13.100, 6.588, -27.240)` (`6.64 Å`) | **Acidic front-rim gatekeeper** (`7M` pos 6); H-bonds `N46`/`S44` & `HOH A:637` (`2.68 Å`) |
| **E383** | E401 | `B:GLU 374` | `N (-8.697, 5.862, -31.357)` (`10.34 Å`) | Backbone `O` anchors `HOH A:650` (`2.54 Å`, part of `650–688–676` cleft triad) |
| **W390** | **F408** | `B:TRP 381` | `CB (-13.384, 11.560, -24.258)` (`7.49 Å`) | Upper-left aromatic rim (`7M` pos 7; `F408W` in `CRY2 7M`) |

---

## 4. Crystallographic Waters & Built-In Blind Validation Benchmark (`7DLI`)

1. **Interior & Rim Waters in `recfinal_7dli_water_loopmodelled.pdb` (`HOH A`):**
   - **Deep Floor Anchor `HOH A:602`** `(-7.069, 3.593, -17.917; B=33.5)` (`5.14 Å` from centroid): H-bonds **`TYR 33.OH` [`Y35`] (`2.39 Å`)** and **`ARG 8.O` [`R10`] (`3.01 Å`)**.
   - **Lower-Front Cleft Triad (`CLOCK W362` Entry Cleft):** **`HOH A:650`** `(-3.337, 3.264, -30.424; B=19.8)`, **`HOH A:688`** `(-2.31, 1.85, -32.27; B=25.4)`, and **`HOH A:676`** `(-1.14, 4.81, -32.92; B=18.4)` form a tight H-bonded triad (`O···O = 2.55 Å, 3.25 Å`) anchored to `GLU 374.O` (`E383`), `ARG 42.N` (`R51`), and `TRP 43` (`W52`).
   - **Gatekeeper & Salt-Bridge Rim Waters:** **`HOH A:637`** `(-15.759, 6.894, -27.095)` & **`HOH A:684`** `(-7.704, 8.138, -27.403)` hydrate `GLU 373` (`E382`); **`HOH A:626`** `(-10.992, 12.573, -16.567)` bridges `LYS 9` (`K11`)–`ASP 92` (`D101`); **`HOH A:670`** `(-5.091, 15.365, -21.350)` bridges the `ARG 284` (`R293`)–`ASP 380` (`D389`) allosteric relay.
2. **Blind Crystal-Water Recovery Benchmark from `7dli.cif` Chain C:**
   - Superposing ordered `7dli.cif` Chain C reveals **two additional interior cavity waters** unmodelled in Chain B: **`C:693`** mapped to **`(-10.979, 9.499, -22.360)`** (`4.37 Å` from centroid, coordinating `R256`/`E103`) and **`C:721`** mapped to **`(-9.731, 1.575, -16.397)`** (`6.15 Å` from centroid, bridging `Y35`/`I36`/`R109`), alongside `C:608` (`0.71 Å` match to `HOH A:602`). Stripping waters (`keep_waters: false`) and testing de novo Loch GCMC recovery of `A:602`, `C:693`, `C:721`, `A:637`, and `A:650–688–676` provides a rigorous experimental benchmark!

---

## 5. Recommended Loch / GCI Dummy-Atom Sphere (`DUM:SPH`)

- **Sphere Centre `(x, y, z)` in `recfinal_7dli_water_loopmodelled.pdb`:** **`(-10.624, 5.300, -21.215)` Å**
  - **Clearance:** `4.34 Å` to nearest heavy atom (`B:ARG 247.NH2` [`R256`]), `3.66 Å` including hydrogens, `12.09 Å` to grafted `WFAGSSN` serine loop, and **`18.99 Å` from the FAD-pocket ligand centroid** (`13.56 Å` min heavy-atom distance — **zero overlap** with the FAD pocket!).
- **Radius Selection:**
  1. **Focused GCI Titration (`R = 8.0 Å`):** $V = 2144.7\text{ \AA}^3$, **`B_equil = -5.957`**, `num_ghost_waters = 213` — encloses the entire `195.8 Å³` secondary-pocket void and all 12 lining residues (`R256, R51, K11, E103, R109, F105, E382, V47, Y35, D101, W390, F257`).
  2. **Full Pocket + Rim $\mu VT$ Discovery (`R = 10.0 Å`):** $V = 4188.8\text{ \AA}^3$, **`B_equil = -5.288`**, `60–90` ghosts at $B_{\mathrm{equil}}$ — captures both the deep cavity and rim/hinge waters (`A:626`, `A:695`, `A:710`, `A:650`).
  - Map into equilibrated AMBER restarts via `gci_map_centre.py --site sec_pocket -10.624 5.300 -21.215 8.0 --min-solute-clearance 2.5`.
