# Mammalian CRY1 Conformational Dynamics, Supramolecular Complex (`CLOCK:BMAL1:PER2:FBXL3`) & Water-Modulating Ligand-Mimicry Blueprint

---

## 1. Supramolecular Circadian Interface Map of Mammalian CRY1

In mouse liver nuclei, PER1–3, CRY1/2, and CK1$\delta$ assemble into a **`~1.9 MDa` (`~40 nm`) supramolecular repressive complex** (*Aryal et al., Mol. Cell* **2017**, 67, 770) that engages the **`~750 kDa` CLOCK:BMAL1** transcription factor (`8OSJ`/`8OSK`/`8OSL`, *Michael et al., Nature* **2023**, 619, 385), while "late" repressive CRY1 binds `CLOCK:BMAL1` directly without PERs. Every partner targets one or more of **three allosterically coupled CRY1 modules** present in `recfinal_7dli_water_loopmodelled.pdb`:

| Partner | Biological Role | CRY1 Target Module & Canonical Residues *(`recfinal` Chain B IDs)* | Partner Hot-Spot Motif We Can Mimic | PDBs & Affinity ($K_D$ / $\mathrm{EC}_{50}$) |
| :--- | :--- | :--- | :--- | :--- |
| **$\mathrm{SCF}^{\mathrm{FBXL3}}$ E3 Ligase** | Ubiquitinates apo CRY1/2 to drive proteasomal turnover | **Primary FAD Pocket + Lid Loop** (`Q289` *`280`*, `W292` *`283`*, `H355` *`346`*, `R358` *`349`*, `S396` *`387`*, `W399` *`390`*, `FFQQFF` *`395A–F`*) + $\alpha 22$ `CC` helix | **C-terminal tail `...M425-P426-T427-W428-COO⁻`**: **`FBXL3 Trp428`** plunges into FAD pocket; `P426` stacks `W292` | `4I6J`, `4MLP`, `7DLI`<br>`Kd < 50–100 nM` (displaced by FAD `~10–40 µM`, PER2, or `KL001` `~0.3–1 µM`) |
| **PER2 CBD** (`1095–1215`) | Corepressor; shields CRY1 from FBXL3; remodels serine loop | **$\alpha 22$ `CC` Helix** (`S477–R495` *`462–475+`*) + **Interfacial $\mathrm{Zn}^{2+}$ Finger** (`C414` *`399`*, `H473` *`458`*, redox `C363–C412` *`354–397`*) + Serine-loop rim | **`PER2 Cys1210` + `Cys1213`** co-chelate tetrahedral **$\mathrm{Zn}^{2+}$** with CRY1 `C414`/`H473`; helices wrap $\alpha 22$ | `4CT0`, `6OF7`, `4U8H`<br>**`Kd ≈ 8–65 nM`** |
| **CLOCK PAS-B** *(Prong 1)* | Primary high-affinity docking anchor onto `CLOCK:BMAL1` | **Secondary Pocket + Serine Loop** (`R51` *`42`*, `W52` *`43`*, `F105` *`96`*, `G106` *`97`*, `R109` *`100`*, `R256` *`247`*, `F257` *`248`*, `E382` *`373`*, `W390` *`381`*, `W40–N46` loop) | **HI Loop `G360-Q361-W362`**: **`CLOCK Trp362`** buries in Secondary Pocket (`W362A` $\to$ 100-fold $K_D$ loss) | `5T5X`, `4F3L`, `6OF7`, `8OSJ`<br>**`Kd = 65 ± 6 nM`** (CRY1) vs **`1.2 ± 0.2 µM`** (CRY2) |
| **BMAL1 TAD** *(Prong 2)* | Sequesters transactivation domain from `CBP/p300` KIX | **C-terminal $\alpha 22$ `CC` Helix & Groove** (`S477, I481, E482, R483, M484, K485, I487, Y488` *`462–475`*) | Amphipathic switch helix **`I602-X-X-S605-L606-F607`** + C-terminal **`V622-P623-W624` (`VPW`)** | NMR CSP/PRE (`10.1038/nsmb.3018`)<br>**`Kd ≈ 1.0 µM`** |
| **CRY1 Autoinhibitory Tail (`Exon 10 + Exon 11`)** | Intramolecular *cis* gate lowering $k_{\mathrm{on}}$ for `CLOCK:BMAL1` (`Δ11` causes human DSPD) | **Exon 11 $\to$ Secondary Pocket** (competes with `CLOCK W362`)<br>**Exon 10 $\to$ FAD / Lid-Loop rim** (boosts `KL101` selectivity) | **Exon 10:** `F513-M514-G515-Y516` (**`FMGY`**)<br>**Exon 11 (`530–553`):** **`ILHYAH`** (`536–541`) + **`QQTHLL`** (`545–550`) | HSQC/`13C` CON NMR + FP (`10.1073/pnas.1920653117`)<br>**`Kd = 4.81 ± 0.95 µM`** (*trans*; *cis* eff. `~0.5–1 mM`) |

### Key Verbatim Mechanistic Quotes
- **Xing et al., *Nature* 2013, 496, 64 (`PMID: 23503662`, `4I6J`):**
  > "Inside the pocket, the side chain of Fbxl3 Trp428 occupies the central space of the cavity, which corresponds to the narrow gap between the isoalloxazine and adenine rings of FAD. While donating a hydrogen bond to the backbone carbonyl group of Gln307 in mCRY2, the indole ring of Trp428 makes multiple hydrophobic contacts with mCRY2. The carboxyl group of Trp428 forms additional hydrogen bonds with mCRY2 Ser414 and a signature arginine residue, Arg376... Overall, this network of interactions anchors the Fbxl3 tail at the very core of the CRY2 cofactor pocket."
- **Schmalen et al., *Cell* 2014, 157, 1203 (`PMID: 24855952`, `4CT0`):**
  > "The interaction between mCRY1 and mPER2 is further mediated by a zinc ion that tetrahedrally coordinates Cys414 from the C-terminal lid with His473, and two Cys residues on mPER2 (residues 1210 and 1213)"

---

## 2. Three Water-Aware Small-Molecule Mimicry Blueprints

### Blueprint 1: Primary FAD Pocket — Mimicking `FBXL3 Trp428` (Stabilizers vs `M47`-Style Destabilizers)
1. **Selective CRY1 Stabilizer (`FBXL3` Antagonist / Period Lengthener):**
   - **Indole/Carbazole Region-1/2 Core (`W428` mimic):** Planar heteroaromatic scaffold stacking `Trp292` (`283`) and `Trp397` (`388`), donating an H-bond toward `Gln289 C=O` (`280`) **while engaging (not desolvating!) the conserved `HOH A 628 – HOH A 689` water wire** (`3.17 Å` from `His355`/`HIS 346` and `2.75 Å` from `Asp387`/`ASP 378`) via a heterocyclic nitrogen acceptor (as seen in water-bridged `KL201`, `6LUE`).
   - **Canonical `Ser396` (`SER 387`) Anchor:** Chiral `(R)-CH(OH)-` or secondary amide H-bonding `Ser396 Oγ` + `Trp397` backbone `NH`.
   - **CRY1-Selective `W399`-Out + `Gln407` Water/Polar Lock:** Project a *m*-disubstituted aryl or sulfonamide vector into the auxiliary cavity opened by **`Trp399` (`TRP 390`) `"out"`**, placing a mild acceptor (nitrile/methoxy/fluoropyridine) to reinforce or water-bridge the **`W399(Nε1)···Q407(Oε1)`** (`GLN 395C`) lid-loop lock.
2. **Selective CRY1 Destabilizer (`M47`-like Degrader):**
   - Direct a steric/polar wedge toward **`Arg293` (`ARG 284`) + `Trp399` (`TRP 390`)** that severs the `W399–Q407` H-bond and forces the `FFQQFF` lid loop outward, disrupting protective `Exon 10 FMGY` / `PER2` capping and promoting nuclear ubiquitination.

### Blueprint 2: Secondary Pocket — First-in-Class PPI Inhibitors Mimicking `CLOCK Trp362` & `CRY1 Exon 11` (`ILHYAH`)
1. **Aromatic Anchor + High-Gain Water-Triad Displacement:**
   - Position a 5/6-substituted **indole, azaindole, benzimidazole, or phenol-pyrazole** (mimicking `CLOCK W362` or `Exon 11 H538–Y539`) into the `(-10.6, 5.3, -21.2)` cavity / `(-3.3, 3.3, -30.4)` cleft to **displace semi-frustrated cavity waters (`C:693`, `C:721`, `HOH A:650/688`)** into bulk while stacking between `Trp52` (`43`), `Phe105` (`96`), `Phe257` (`248`), and `Trp390` (`381`).
2. **Cationic-Rim Salt-Bridge Clamp (`Q361` / `Exon 11 D543` mimic):**
   - Append an **acylsulfonamide, tetrazole, or carboxylate** engaging the essential **`Arg109` (`ARG 100`) / `Arg51` (`ARG 42`) / `Arg256` (`ARG 247`)** guanidinium wall (`R109Q` alone abolishes `CLOCK:BMAL1` binding) and H-bonding **`Glu382` (`GLU 373`)**.
3. **Conserved Floor-Water Bridge (`HOH A:602` & `HOH A:676`):**
   - Retain and H-bond *through* the tightly anchored floor water **`HOH A:602`** (`2.39 Å` to `Tyr35` [`TYR 33`], `B=33.5`) and deep corner water **`HOH A:676`** (`B=18.4`) via a distal nitrile/pyridine acceptor rather than paying an unfavorable desolvation penalty.
4. **Serine-Loop Gate Trap (CRY1 vs CRY2 Selectivity):**
   - Exploit CRY1's unique `Gly43`/`Asn46` flexibility (`A61`/`S64` in CRY2) with a rigidified spirocyclic/peptidomimetic arm engaging the `N46–E382` gate to block `CLOCK PAS-B` (`K_D = 65 nM`) and shorten circadian period.

### Blueprint 3: $\alpha 22$ Coiled-Coil (`CC`) & `Cys414/His473` Interfacial $\mathrm{Zn}^{2+}$ Allosteric Site
- **Reversible-Covalent / $\mathrm{Zn}^{2+}$-Binding Modulators at `Cys414` (`CYS B 399`) + `His473` (`HIS B 458`):** Surface-exposed `Cys414` sits directly between the `FFQQFF` lid-loop C-anchor and the $\alpha 22$ `CC` helix (`SER 462–GLN 475`, `I481–R483–M484–I487`). Targeting the `C414–H473–M484` groove (or mimicking `BMAL1 TAD`'s `VPW` motif on $\alpha 22$) blocks `PER2 CBD` $\mathrm{Zn}^{2+}$-finger completion and allosterically tugs the FAD lid loop.

---

## 3. Protein Dynamics & Why Global `Cα` Restraints in `csbrt` Must Be Relaxed for CRY1

In `csbrt/src/csbrt/ev71_loch_common.py` (`CA_RESTRAINT_K = 100.0 kJ mol⁻¹ nm⁻²`), restraining **all** protein `Cα` atoms during `UVT1`, `UVT2`, and `production` imposes a **`17.6 kcal/mol` (`~29.5 k_B T`) artificial penalty** against the documented `3.5 Å` holo/apo shift of the 6-residue `FFQQFF` lid loop — completely freezing:
1. **Corridor 1 (`FAD Pocket <-> W399 out/in <-> Lid Loop FFQQFF <-> C414/α22 CC`):** Prevents gated water channels between `W399` (`TRP 390`), `Q407` (`GLN 395C`), and bulk solvent from opening/closing across ligands.
2. **Corridor 2 (`Secondary Pocket <-> Serine Loop W40–N46 <-> E382 <-> R293`):** Prevents `5–10 Å` serine-loop breathing and `R293`-coupled pocket-volume fluctuations (*Gül et al. JBC 2020*).

### Actionable Protocol Upgrades for CRY1 GCMC & FEP
1. **Selective Loop Unrestraining in `ca_restraints()` (`ev71_loch_common.py`):**
   - **FAD-Pocket runs:** Exclude `Chain B resSeq 387–399` (canonical `Ser396–Cys414`, covering `W399`, `395A–395F` `FFQQFF`, and `H411–C414`) and `resSeq 280–287` (`Gln289–Phe296`) from `Cα` restraints.
   - **Secondary-Pocket runs:** After grafting `WFAGSSN` (`37A–37G` from `7dli.cif` Chain C), exclude `resSeq 36–46` (`Asp38–Leu55`, serine loop + $\alpha 2$ N-cap) and `resSeq 97–100` (`Gly106–Arg109`).
2. **Multi-State Seeding (`diffusion_samples: 20` + Tautomer Check):**
   - Seed Loch GCMC from both `W399-out` and `W399-in` receptor medoids, and explicitly compare **`His355` (`HIS B 346`) `HID` vs `HIE`** tautomers (which invert the H-bond dipole of the entire 5-water `HOH 628–689–699–690–660` wire).
