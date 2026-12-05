# Mammalian CRY1 Primary FAD-Binding Pocket & Lid Loop (`7DLI`) — Structural Audit, Key Residues, Crystal Waters & Loch GCMC Specification

---

## 1. Construct Identity, 3-Regime Numbering Map & Structural Alerts

### 1.1 Species Identity Correction
PDB **7DLI** (`protein_prep/inputs/7dli.cif`) is **mammalian (*Mus musculus*) Cryptochrome-1 (`CRY1_MOUSE`, UniProt `P97784`, PHR domain `1–496`)** co-crystallized with **KL001 (`H8X`)** at `2.20 Å` resolution (*Miller, Srivastava, Nagai, Aikawa, Tama & Hirota*, *PNAS* **2021**, *118*, e2026191118; DOI: `10.1073/pnas.2026191118`; PMID: `34172584`) — **not** *Drosophila* CRY as stated in `protein_prep/README.md`. Mouse and human CRY1 (`Q16526`) share **1:1 identical residue numbering across `1–496`**.

### 1.2 Exact 3-Regime Residue Numbering Map (`recfinal_7dli_water_loopmodelled.pdb` vs Canonical CRY1)
Because `recfinal_7dli_water.pdb` was sequentially renumbered `1..475` across two unmodelled segments (`M1–G2` and the 7-residue serine loop `W40–N46`), while the 6-residue FAD lid loop (`FFQQFF`) was grafted using insertion codes `395A–395F`, **core FAD-pocket residues are shifted by `-9`** and **post-lid-loop residues are shifted by `-15`**:

| Structural Segment | Canonical mCRY1 / hCRY1 (`P97784` / `Q16526`) | `7dli.cif` `label_seq_id` (`+2` tag) | `recfinal_7dli_water_loopmodelled.pdb` (`Chain B`) | Offset (`PDB - Canonical`) | Notes |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Expression tag + N-term | `-1..0` (`GT`), `M1..G2` | `1..4` | *absent* | — | Disordered N-terminus |
| **Regime 1** | `Val3 .. Pro39` | `5 .. 41` | **`1 .. 37`** | **`-2`** | $\alpha/\beta$ Rossmann-like core start |
| **Gap 1 (Serine Loop)** | **`Trp40 .. Asn46` (`WFAGSSN`)** | `42 .. 48` | *absent (numbered over)* | — | `11.43 Å` `C(37)–N(38)` break (`~20–30 Å` from FAD pocket; see `04_cry1_secondary_pocket_and_serine_loop.md`) |
| **Regime 2 (Core FAD Pocket)** | **`Val47 .. Ser404`** | `49 .. 406` | **`38 .. 395`** | **`-9`** | Contains `Q289->280`, `W292->283`, `H355->346`, `R358->349`, `H359->350`, `S396->387`, `W399->390`, `S404->395` |
| **Gap 2 (FAD Lid Loop)** | **`Phe405 .. Phe410` (`FFQQFF`)** | `407 .. 412` | **`395A .. 395F`** | **iCode `395A–F`** | `F405=395A`, `F406=395B`, **`Q407=395C`**, `Q408=395D`, `F409=395E`, `F410=395F` |
| **Regime 3 (Post-Lid & $\alpha 22$ CC)** | **`His411 .. Gln490`** | `413 .. 492` | **`396 .. 475`** | **`-15`** | `H411->396`, `C412->397`, `Y413->398`, `C414->399`, `H473->458`, $\alpha 22$ `S477..Q490 -> 462..475` |
| Unresolved C-tail | `Leu491 .. Gly496` (`LSRYRG`) | `493 .. 498` | *absent* | — | End of PHR construct |

### 1.3 Two Preparation Artifacts to Clean Before FAD-Pocket GCMC/FEP
1. **Gatekeeper `Trp399` (`TRP B 390`) Indole $\chi_2$ Clash:** In `7dli.cif` Chain B, `Trp399` was deposited truncated at `CB` due to partial disorder, whereas **Chain A** resolves the full `Trp399` indole in the native CRY1 **"out"** conformation (`minDist` to `H8X` = `4.25 Å`). During apo preparation of `recfinal_7dli_water.pdb`, `TRP B 390` was rebuilt with its 6-membered benzene ring (`CE3 = (-9.695, 24.756, -33.157)`, `CZ3 = (-8.486, 25.474, -33.152)`) flipped inward, clashing at **`0.66 Å`** with crystallographic `H8X` `C12` (`1.08 Å` with SDF `7dli`). Superposing `7dli.cif` **Chain A** onto `recfinal` Chain B restores the clash-free CRY1 `"out"` rotamer: **`NE1 = (-11.501, 27.455, -33.500)`**, **`CZ3 = (-12.785, 27.410, -29.610)`**, **`CH2 = (-12.232, 28.611, -30.075)`**, paired cleanly with lid-loop **`Gln407` (`GLN 395C`, `OE1 = (-12.840, 28.819, -34.982)`)**.
2. **41 Unsuperposed NCS Carryover Waters (`HOH B 604..743`, `HOH C 601..727`):** Of the 170 waters in `recfinal_7dli_water.pdb`, **`HOH A 601..729` (129 waters)** are transformed into the exact `recfinal` Chain B frame (`<1.0 Å` match to `7dli.cif` Chain B waters), whereas the 41 `HOH B`/`HOH C` records sit `20–55 Å` away in bulk in the unrotated crystal frame and can be dropped alongside `LYS C 113`.

---

## 2. Complete FAD-Pocket & Lid-Loop Residue Mapping Table (`recfinal_7dli_water_loopmodelled.pdb`)

| Canonical mCRY1 (`P97784`) | mCRY2 Equiv. | `recfinal` (`Chain B resSeq`) | Subsite & Functional Role | `CA (x, y, z)` (Å) | Key Side-Chain Atom `(x, y, z)` (Å) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Met239** | Met257 | **`MET 230`** | Adenine/furan ceiling (`4.69 Å` to `KL001`) | `(2.742, 24.946, -30.151)` | `SD = (2.502, 25.656, -27.324)` |
| **Asn240** | Asn258 | **`ASN 231`** | Polar ceiling near `His355` (`5.12 Å` to `KL001`) | `(2.570, 25.329, -33.943)` | `OD1 = (-0.128, 24.834, -33.935)` |
| **Ser252** | Ser270 | **`SER 243`** | **Phosphate-loop water-channel hub** (`HOH 657, 660, 689`) | `(0.724, 15.682, -23.921)` | `OG = (0.794, 15.445, -26.350)` |
| **Arg256** | Arg274 | **`ARG 247`** | Portal residue bridging between FAD cleft & Secondary Pocket | `(-3.754, 12.519, -20.835)` | `NH1 = (-7.634, 10.573, -23.485)` |
| **Gln289** | Gln307 | **`GLN 280`** | **Affinity-Region polar switch**; backbone `C=O` binds `FBXL3 W428`; side chain rotates `"in"` to H-bond `TH129`/`TH303` & `HOH 690` | `(-1.732, 24.448, -23.058)` | `OE1 = (1.927, 22.206, -23.167)`; `NE2 = (0.901, 20.197, -23.433)` |
| **Trp292** | Trp310 | **`TRP 283`** | **Hydrophobic Region 1 aromatic wall**; stacks `KL001`, `KL044`, `KL201`, `M47`, `FBXL3 P426` | `(-7.225, 25.039, -23.414)` | `NE1 = (-6.154, 28.299, -26.373)`; `CZ3 = (-9.770, 26.722, -27.466)` |
| **Arg293** | Arg311 | **`ARG 284`** | **Allosteric hub** (`M47` sensitivity + `R293H` secondary-pocket coupling; H-bonds `HOH 670`) | `(-7.285, 21.479, -22.059)` | `NE = (-5.786, 17.565, -18.730)`; `NH2 = (-5.083, 16.331, -17.693)` |
| **Phe295** | Phe313 | **`PHE 286`** | Auxiliary-pocket wall (`TH129`/`TH303` `W399` ejection subsite) | `(-11.776, 24.514, -21.271)` | `CZ = (-14.339, 26.649, -25.208)` |
| **Phe296** | Phe314 | **`PHE 287`** | **Hydrophobic Region 1 annulus** (`4.35 Å` to `KL001`) | `(-12.695, 21.408, -23.280)` | `CE2 = (-10.256, 22.646, -27.175)` |
| **Trp352** | Trp370 | **`TRP 343`** | Deep water-wire anchor; `NE1` H-bonds `HOH 689` (`2.84 Å`) | `(1.383, 11.456, -31.942)` | `NE1 = (1.956, 15.555, -29.974)` |
| **His355** | His373 | **`HIS 346`** | **Central Affinity-Region `HID`**; `NE2` H-bonds buried `HOH 628` (`3.17 Å`) & `HOH 689` (`3.36 Å`) | `(-1.211, 20.071, -34.099)` | `ND1 = (-1.243, 21.716, -30.636)`; `NE2 = (-1.676, 19.801, -29.779)` |
| **Arg358** | Arg376 | **`ARG 349`** | **Signature FAD-pocket floor anchor**; binds `FBXL3 W428 -COO⁻`, `TH129`/`TH303`, & `HOH 628` (`3.23 Å`) | `(-4.088, 17.287, -37.120)` | `NH1 = (-3.306, 15.937, -30.559)`; `NH2 = (-1.042, 15.526, -30.813)` |
| **His359** | His377 | **`HIS 350`** | **Affinity-Region inner wall `HID`**; H-bonds `KL044` (`6KX5`) | `(-5.582, 20.378, -38.785)` | `NE2 = (-5.457, 23.326, -35.466)` |
| **Cys363** | Cys381 | **`CYS 354`** | Redox dithiol partner of `Cys412` (`CYS 397`, `Sγ···Sγ = 4.19 Å`) | `(-9.881, 19.414, -42.762)` | `SG = (-9.586, 21.591, -44.505)` |
| **Phe381** | Phe399 | **`PHE 372`** | **Hydrophobic Region 2 base** (`3.50 Å` to `KL001` carbazole) | `(-7.981, 9.572, -33.380)` | `CE2 = (-6.539, 14.023, -35.005)` |
| **Leu385** | Leu403 | **`LEU 376`** | Hydrophobic Region 2 base (`3.64 Å` to `KL001`) | `(-3.696, 9.214, -30.699)` | `CD2 = (-4.823, 12.976, -31.276)` |
| **Asp387** | Asp405 | **`ASP 378`** | **Buried water anchor**; salt-bridges `Arg358` & H-bonds `HOH 628` (`2.75 Å`) | `(-3.104, 12.454, -26.157)` | `OD2 = (-1.190, 15.026, -27.985)` |
| **Ile392** | Ile410 | **`ILE 383`** | Hydrophobic Region 2 clamp (`3.63 Å` to `KL001`) | `(-10.326, 17.552, -26.323)` | `CG2 = (-8.103, 18.636, -26.694)` |
| **Asn393** | Asn411 | **`ASN 384`** | Deep carbazole/isoalloxazine polar contact (`3.38 Å` to `KL001`) | `(-10.706, 15.102, -29.221)` | `OD1 = (-9.734, 13.491, -31.341)` |
| **Ser396** | Ser414 | **`SER 387`** | **Canonical H-bond anchor** for `KL001 (2R)-OH`, `KL101`, `KL044`, `TH301`, `FBXL3 W428` | `(-11.212, 19.868, -31.580)` | `OG = (-9.106, 19.881, -30.354)` |
| **Trp397** | Trp415 | **`TRP 388`** | **Hydrophobic Region 2 π-stacking clamp** (`KL001` carbazole, `KL101` xylyl) | `(-12.947, 17.784, -34.272)` | `CE2 = (-10.588, 14.295, -35.822)` |
| **Trp399** | **Trp417** | **`TRP 390`** | **Isoform-Selectivity Gatekeeper Trp** (`"out"` in CRY1 vs `"in"` in CRY2; `W399L` abolishes `M47`) | `(-13.887, 23.098, -34.320)` | *Chain A `"out"`*: `NE1 = (-11.501, 27.455, -33.500)`, `CZ3 = (-12.785, 27.410, -29.610)` |
| **Leu400** | Leu418 | **`LEU 391`** | Region 1/2 neck (`3.62 Å` to `KL001`; `CH–Cl` contact in `KL044`) | `(-11.922, 21.851, -37.333)` | `CG = (-9.454, 21.180, -36.952)` |
| **Ser404** | **Val422** | **`SER 395`** | N-hinge of lid loop (isoform-divergent) | `(-19.010, 25.042, -33.620)` | `OG = (-18.057, 26.362, -31.854)` |
| **Phe405–Phe406** | Gly423–**Phe424** | **`PHE 395A–395B`** | Lid loop positions 1–2 (rim of Region 1; `F424` stabilizes `W417` `"in"` in CRY2) | `395A: (-17.935, 26.955, -30.970)` | `395A CE2 = (-16.354, 22.799, -29.570)` |
| **Gln407** | Gln425 | **`GLN 395C`** | **Key CRY1 Lid-Loop Selectivity Determinant**; stabilizes `W399` `"out"` via `NE1–OE1`/aryl interaction | `(-15.994, 28.749, -35.731)` | `OE1 = (-12.840, 28.819, -34.982)`; `NE2 = (-11.879, 28.637, -36.995)` |
| **Gln408–Phe410** | Lys426–Phe428 | **`395D–395F`** | Lid loop positions 4–6 (`Phe409` / `395E` π-stacks benzophenone in `TH129`/`TH303`) | `395E: (-15.428, 28.609, -42.129)` | `395E CZ = (-14.236, 25.663, -46.100)` |
| **His411–Cys414** | His429–Cys432 | **`396–399`** | Post-lid-loop `HCYC` motif (`Cys412=397` redox; `Cys414=399` + `His473=458` chelate interfacial $\mathrm{Zn}^{2+}$ with `PER2`) | `399: (-4.273, 22.374, -49.491)` | `399 SG = (-2.912, 22.377, -51.954)` |

---

## 3. Crystallographic Water Wire Inside the FAD Pocket (`recfinal_7dli_water.pdb`)

Five aligned crystallographic waters form a continuous hydrogen-bonded wire across the polar **Affinity Region** and **Phosphate-Loop Portal**:

| Water ID | `7dli.cif` Chain B Match (`Δr`) | `(x, y, z)` in `recfinal` (Å) | `B` (Å²) | Dist to `KL001` (Å) | First-Shell H-Bonds ($\le 3.5\text{ \AA}$) & Role |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`HOH A 628`** | `HOH B 622` (`0.96 Å`) | **`(-2.492, 17.448, -27.823)`** | `26.05` | **`3.56`** | **`ASP 378:OD2` (`2.75`)**, **`HIS 346:NE2` (`3.17`)**, **`ARG 349:NH1` (`3.23`)**, **`HOH A 689` (`3.48`)** — **Core buried keystone water** beside carbazole! |
| **`HOH A 689`** | `HOH B 701` (`0.53 Å`) | **`(0.848, 17.851, -28.712)`** | `25.55` | `6.60` | **`TRP 343:NE1` (`2.84`)**, **`HIS 346:NE2` (`3.36`)**, **`SER 243:OG` (`3.37`)**, `HOH A 628` (`3.48`), `HOH A 699` (`3.38`) — Central 4-coordinated relay water |
| **`HOH A 699`** | `HOH B 723` (`1.01 Å`) | **`(1.454, 19.941, -31.289)`** | `29.51` | `6.61` | **`HIS 346:N` (`3.16`)**, `HIS 346:ND1` (`3.29`), `HOH A 689` (`3.38`) — Upper `His355` hydration anchor |
| **`HOH A 690`** | `HOH B 712` (`~1.9 Å`) | **`(3.880, 18.930, -24.680)`** | `21.60` | `7.80` | **`GLN 280` (`Gln289`, `3.27`)**, `HOH A 660` (`2.91`) — Connects water wire to flexible `Gln289` switch |
| **`HOH A 660`** | `HOH B 694` (`0.43 Å`) | **`(3.116, 16.270, -26.525)`** | `22.05` | `9.36` | **`SER 243:OG` (`2.47`)**, `SER 243:N` (`2.90`) — Phosphate-loop portal anchor |
| **`HOH A 657`** | `HOH B 691` (`0.18 Å`) | **`(-2.915, 15.890, -22.898)`** | `23.43` | `6.58` | **`SER 243:O` (`2.74`)**, `HOH A 670` (`2.72`) — Solvent-entry channel linking toward `Arg293`/`Asp389` (`HOH A 670`) |

---

## 4. Key Experimental Literature Benchmarks (FAD Pocket & Lid Loop)

- **Miller et al., *PNAS* 2021, 118, e2026191118 (`10.1073/pnas.2026191118`, PMID `34172584`; PDBs `7D0M`, `7D0N`, `7DLI`, `7D19`, `7D1C`):**
  - Verbatim title in `7dli.cif`: *"Structural differences in the FAD-binding pockets and lid loops of mammalian CRY1 and CRY2 for isoform-selective regulation."*
  - Establishes intrinsic **`Trp399` `"out"` + `Gln407`** stabilization in CRY1 vs **`Trp417` `"in"` + `Phe424`** in CRY2; reciprocal lid-loop mutagenesis diminishes/inverts isoform-selective thermal stabilization ($\Delta T_m$) and cellular response; bulky benzophenone derivatives (`TH129` `7D19`, `TH303` `7D1C`) induce `Gln289` `"in"` rotation, eject `Trp399` into an auxiliary subpocket (`F295, F296, M398, S404`), and stack against lid-loop `Phe409` (`395E`).
- **Miller et al., *Nat. Chem. Biol.* 2020, 16, 676–685 (`10.1038/s41589-020-0505-1`, PMID `32015523`; PDBs `6KX4–6KX8`):**
  - `KL101` (`6KX6`, CRY1-selective) matches intrinsic `Trp399` `"out"`; `TH301` (`6KX7/8`, CRY2-selective, $\log[\mathrm{EC}_{3\mathrm{h}}] \approx -6.03$, $\sim 0.9\ \mu\text{M}$) requires an unfavorable `"out" -> "in"` flip of `Trp399` in CRY1; cellular isoform selectivity additionally requires the disordered C-terminal tail (Exon 10).
- **Miller et al., *Cell Chem. Biol.* 2020, 27, 1192 (`10.1016/j.chembiol.2020.05.008`, PMID `32502390`; PDB `6LUE` `KL201`) & Miller et al., *PNAS* 2022, 119, e2203936119 (`10.1073/pnas.2203936119`, PMID `36161947`; PDB `7V8Z` `SHP656`/`SHP1703`):**
  - `KL201` (`6LUE`) relies on **ordered intra-pocket water bridges** for polar recognition while stabilizing `Trp399` `"out"`; `SHP656`/`SHP1703` ($\le 1\ \mu\text{M}$ *Per2* repression) achieves CRY2 selectivity via `Trp417` `"in"` compatibility.
- **Gul et al., *Nat. Commun.* 2022, 13, 6742 (`10.1038/s41467-022-34582-1`, PMID `36347961`):**
  - `M47` binds the CRY1 FAD pocket (`Trp399`, `Trp292`, `Arg293`) as a **CRY1-selective destabilizer**; `W399L` / `R293A` abolishes `M47` binding and CRY1 degradation.

---

## 5. Recommended Loch GCMC / GCI Sphere Parameters (FAD Pocket)

- **Recommended Loch $\mu VT$ Discovery Sphere (Apo & Holo):**
  - **Centre `(x, y, z)` in `recfinal_7dli_water_loopmodelled.pdb`:** **`(-5.500, 20.500, -30.500)` Å** *(shifted `~1.0 Å` from the `KL001` centroid `(-6.679, 20.721, -31.201)` toward the `His355`/`Arg358`/`HOH 628` polar wire)*.
  - **Radius:** **`R = 10.0 Å`** (`B_equil = -5.288`, `45–60` ghosts for $\mu VT$ at $B_{\mathrm{equil}}$) — encloses all three FAD subsites, all 6 ligands in `cry1_ligands.sdf` (`<= 9.6 Å`), the entire `HOH 628–689–699–657` water wire, `Gln289`, `Ser396`, `His355`, `Arg358`, `Asp387`, and `Trp399`.
  - **Extended Lid-Loop / Auxiliary-Pocket Option:** **`R = 12.5 Å`** at `(-5.500, 20.500, -30.500)` to include `Gln407` (`GLN 395C`, `11.97 Å`) and `W399`-out $\leftrightarrow$ lid-loop interfacial waters.
- **Recommended Focused GCI Titration Site (Replaces the Placeholder Site in `gci_loch_paper.tex`):**
  - **Buried `HOH A 628` (`His355`–`Asp387`–`Arg358`) Triad:** Centre **`(-2.492, 17.448, -27.823)` Å**, **`R = 4.0 Å`** (`B_equil = -8.037`, `100` ghosts) to titrate the primary conserved buried water, **or `R = 6.0 Å`** at **`(-0.800, 18.200, -28.500)` Å** (`B_equil = -6.820`, `150` ghosts) to capture the cooperative 3-water `HOH 628–689–699` wire!
