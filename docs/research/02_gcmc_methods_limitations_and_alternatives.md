# GCMC Water-Network Sampling (`Loch`, `grand`, `GCNCMC`, `GCI`): Limitations, Failure Modes & Competing Approaches

---

## 1. Theoretical Lineage & Ross et al. (2017) Standard-State Volume Correction

### 1.1 Open-Subvolume GCMC & GPU Reaction-Field Filtering
- **Adams (*Mol. Phys.* 1974, 28, 1241; 1975, 29, 307):** Expresses $\mu VT$ insertion/deletion acceptance via $B = \beta\mu_{\mathrm{ex}} + \ln(V_{\mathrm{GCMC}}/V^\circ)$ ($V^\circ = 30.345\text{ \AA}^3$ for TIP3P):
  $$P_{\mathrm{ins}}(N \to N+1) = \min\!\left[1,\, \frac{1}{N+1} e^{B} e^{-\beta \Delta U}\right], \qquad P_{\mathrm{del}}(N \to N-1) = \min\!\left[1,\, N e^{-B} e^{-\beta \Delta U}\right]$$
- **Mezei (*Mol. Phys.* 1980, 40, 901; 1987, 61, 565)** & **Woo, Dinner & Roux (*JCP* 2004, 121, 6392) / Deng & Roux (*JCP* 2008, 128, 115103):** Introduced cavity-biased GCMC and localized binding-site $\mu VT$ spheres interleaved with MD and alchemical FEP.
- **Samways, Bruce Macdonald & Essex (*JCIM* 2020, 60, 4436 — `grand`):** Implemented pre-allocated topology **ghost waters** in OpenMM toggled via nonbonded exclusions.
- **Ross, Russell, Deng, Lu, Harder, Abel & Wang (*JCTC* 2020, 16, 6061) + Gelb (*JCP* 2003, 118, 7747):** Basis of GPU batch GCMC in Schrödinger `FEP+`, OpenBioSim **`Loch`**, and Cresset `Flare`: thousands of parallel GPU trials are filtered on a fast **reaction-field (`RF`)** potential to propose one candidate, followed by an exact **PME** Metropolis correction $\min[1, \exp(-\beta(\Delta U_{\mathrm{PME}} - \Delta U_{\mathrm{RF}}))]$.
- **Melling, Samways, Ge, Mobley & Essex (*JCTC* 2023, 19, 1050 — `GCNCMC`):** Replaces instantaneous insertions with short nonequilibrium alchemical switching + MD relaxation, raising bulk TIP3P acceptance from **`0.028%`** to **`~40%`**.
- **Hui & de Groot (*JCTC* 2026, `10.1021/acs.jctc.6c00593` — `GrandFEP`):** Combines GCMC (or constant-$N$ **Water-swap MC** for $NPT$/membrane compatibility) with **REST2** solute/pocket tempering and **Terminal-Flip MC (`TFMC`)**.

### 1.2 Critical Equation Audit for `gci_analyse.py` & `docs/paper/gci_loch_paper.tex`
In `csbrt/src/csbrt/gci_analyse.py` (line 280) and `docs/paper/gci_loch_paper.tex` (Eq. 2), Grand Canonical Integration (GCI) is implemented using the original **Ross, Bodnarchuk & Essex (*JACS* 2015, Eq. 19)** expression:
$$\Delta F_{\mathrm{bind}}^{2015}(N) = k_{\mathrm{B}}T\!\left[N B_N - \ln N! - \int_{-\infty}^{B_N}\langle N\rangle(B)\,\mathrm{d}B\right] - N\mu_{\mathrm{hyd}}$$
In **Ross, Bruce Macdonald, Cave-Ayland, Cabedo Martinez & Essex (*JCTC* 2017, 13, 6373–6381, `PMC5729546`)**, the authors identified a **missing standard-state volume correction** in the 2015 formula: matching the grand canonical partition function $\Xi(B)$ to bulk water at $B_{\mathrm{equil}} = \beta\mu_{\mathrm{hyd}} + \ln(V_{\mathrm{GCMC}}/V^\circ)$ **cancels $-\ln N!$ and introduces $-N k_{\mathrm{B}}T \ln(V_{\mathrm{GCMC}}/V^\circ)$**:
$$\Delta G^\circ_{\mathrm{bind}}(0 \to N) = k_{\mathrm{B}}T\!\left[N B_N - \int_{-\infty}^{B_N}\langle N\rangle(B)\,\mathrm{d}B - N\ln\!\left(\frac{V_{\mathrm{GCMC}}}{V^\circ}\right)\right] - N\mu_{\mathrm{hyd}} = k_{\mathrm{B}}T\!\left[N(B_N - B_{\mathrm{equil}}) - \int_{-\infty}^{B_N}\langle N\rangle(B)\,\mathrm{d}B\right]$$
- **Physical properties of the 2017 equation:**
  1. $\partial \Delta G^\circ_{\mathrm{bind}}/\partial N = k_{\mathrm{B}}T(B_N - B_{\mathrm{equil}}) = 0 \iff B_{N^*} = B_{\mathrm{equil}}$, guaranteeing $N^* \approx \langle N\rangle(B_{\mathrm{equil}})$.
  2. $\Delta G^\circ_{\mathrm{bind}}$ is strictly invariant to sphere radius $r$ enclosing an isolated site.
  3. At $r = 4.0\text{ \AA}$ ($V_{\mathrm{GCMC}}/V^\circ = 8.834$, $\ln(V_{\mathrm{GCMC}}/V^\circ) = 2.179$), the difference $\Delta G^\circ_{2017} - \Delta F_{2015} = k_{\mathrm{B}}T[\ln N! - 2.179\,N]$ equals **`-1.30 kcal/mol`** ($N=1$), **`-2.18 kcal/mol`** ($N=2$), and **`-2.83 kcal/mol`** ($N=3$) — directly relevant to Table 2 of `gci_loch_paper.tex`.

---

## 2. Head-to-Head Comparison of Pocket Hydration Approaches

| Method / Family | Ensemble / Physics | Multi-Water Cooperativity? | Newtonian Kinetics? | Protein Breathing? | Typical GPU Cost | Open-Source / Commercial Tools |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Instantaneous GCMC/MD** (`Loch`, `grand`, `FEP+`) | Hybrid $\mu VT$ MC + $NVT$ MD (Gelb RF$\to$PME filter in `Loch`/`FEP+`) | **Yes** (joint $P(N, \mathbf{r}^N)$ at $B_{\mathrm{equil}}$) | **No** (MC teleports water) | **Partial** (fails if dry cavity collapses) | `~1.1–1.2x` (`FEP+`); `~2–3x` (`Loch`/`grand`) | **`loch`** + **`somd2`**, **`grand`**; Comm: `FEP+`, `Flare` |
| **GCI / RE-GCMC** (Ross 2015, 2017) | Multi-window $\mu VT$ titration across $B$ ladder (`20–36` windows) | **Yes (Rigorous $\Delta G^\circ_{\mathrm{bind}}(N)$)** | **No** | **Restricted** ($C_\alpha$ restraints common) | `~50–180 ns` MD (`~3–7` GPU-d serial; hours arrayed) | **`loch`** (`csbrt` port), **`grand`**, **`ProtoMS`** |
| **GCNCMC/MD** (Melling 2023) | $\mu VT$ nonequilibrium alchemical switching + $NVT$ MD | **Yes** (penetrates congested H-bond networks) | **No** | **Yes (Local)** (NCMC relaxes clashing side chains) | `~3–10x` MD | **`grand`** (`GCNCMCSampler`) |
| **GCMC / Water-Swap + REST2** (`GrandFEP`, `FEP+`) | $\mu VT$ or constant-$N$ $NPT$ Water-Swap + Hamiltonian solute tempering | **Yes** (along $\lambda$ RBFE edges) | **No** | **Yes (Strong)** (tempers loops/rotamers + ligand) | `4–12` GPU-h/edge (`12–16` $\lambda \times 5\text{ ns}$) | **`GrandFEP`** (OpenMM); Comm: `FEP+` |
| **Site IST** (`WaterMap`, `WATsite`, `STOW`) | Fixed-$N$ MD + 1st/2nd-order Inhomogeneous Solvation Theory | **Weak** (single-site clustering; pairwise truncation) | **Yes** (if unrestrained; buried exchange slow) | **Restricted** (`WaterMap` restrains protein; `WATsite` free) | `0.5–2` GPU-h (`2–20 ns` MD) | **`WATsite`**, **`STOW`**; Comm: **`WaterMap`** |
| **Grid IST** (`GIST`, `GIST-GPU`, `SSTMap`) | Fixed-$N$ MD + 3D voxel $\Delta E_{\mathrm{sw}}, \Delta E_{\mathrm{ww}}, T\Delta S^{\mathrm{trans,orient}}$ | **Partial** (captures mean $\Delta E_{\mathrm{ww}}$, misses discrete switches) | **Yes** | **Restricted** (solute restrained to align grid) | `1–4` GPU-h (`10–100 ns` MD + GPU post-proc) | **`CPPTRAJ GIST`**, **`GIST-GPU`**, **`SSTMap`** |
| **Integral Equation** (`3D-RISM` + `Placevent`) | 3D Ornstein–Zernike + Kovalenko–Hirata (`KH`) closure | **Mean-Field Only** (over-wets apolar cavities) | **No** | **No** (rigid static structure) | `1–15 min` (CPU/GPU) | **`AmberTools rism3d`** + **`Placevent`** |
| **Grid / Empirical Probes** (`SZMAP`, `WaterFLAP`, `WarPP`) | Semicontinuum PB probe, GRID, or empirical H-bond geometry | **No / Heuristic** | **No** | **No** (rigid receptor) | `~1 s` (`WarPP`) to `15 min` (`SZMAP`) | **`Dowser++`**; Comm: `SZMAP`, `WaterFLAP`, `WarPP` |
| **NCMC Water Hopping** (`BLUES`) | Fixed-$N$ MD + NCMC single-water decoupling/translation | **Partial** | **No** (at jumps) | **Yes (Local)** | High (less efficient than `grand`, Ge 2022) | **`BLUES`** (`MobleyLab/blues`) |
| **Enhanced Newtonian MD** (`Funnel/Water-MetaD`, `OPES`, `λ-ABF-OPES`) | Biased continuous $NPT$/$NVT$ MD along hydration/$\lambda$ CVs | **Yes** (collective wetting/dewetting free-energy surfaces) | **Yes (Reweightable $\tau_{\mathrm{res}}$)** | **Yes (Full $NPT$ loop gating)** | `4–24` GPU-h (`20–200 ns` multi-walker) | **`PLUMED`** + **`OpenMM`/`GROMACS`**, **`Colvars`** |
| **Deep Learning / Equivariant Diffusion** (`HydraProt`, `SuperWater`) | 3D U-Net or $SE(3)$-equivariant score-based diffusion on PDBs | **Static PDB Prior Only** (no $\mu$ or $\Delta G$) | **No** | **No** (static input, 100 K PDB bias) | `0.3–3 s` on 1 GPU | **`HydraProt`**, **`GalaxyWater-CNN`**, **`SuperWater`** |

---

## 3. Documented Failure Modes of GCMC & Why the 44-Edge EV-A71 GCMC-FEP A/B Saw No Gain

1. **Instantaneous Insertion Collapse (`<0.5%` acceptance) in Congested Networks:** Bulk TIP3P acceptance is `0.028%` (*Melling et al. JCTC 2023*); correlated multi-water shifts cannot occur in a zero-step insertion without NCMC relaxation or intervening MD.
2. **Dry-Cavity Collapse & Protein Gating (*Ge et al. JCTC 2022; JCAMD 2022*):** Across 21 benchmark targets stripped of buried waters, `grand` GCMC **failed completely in 5/21 systems** because side chains/loops collapsed into the dry cavity (`0.0%` insertion acceptance); **GCNCMC** rescued 4 of those 5. Conversely, applying strong $C_\alpha$ restraints (`100 kJ/mol/nm²`) prevents collapse at the cost of freezing coupled loop-wetting reorganization ($\Delta G_{\mathrm{reorg}}$).
3. **$\mu VT$ Barostat Incompatibility & Cumulative Ghost Drain:** Barostats cannot run during $\mu VT$ moves (motivating constant-$N$ Water-swap MC in `GrandFEP` 2026), and inserted waters diffusing out of solvent-exposed spheres cumulatively drain finite OpenMM ghost pools (`27` ghosts crashed over `5 ns` in CRY1/KL101 despite `26/27` surviving `4 ps`).
4. **Reaction-Field (`RF`) Proposal Mismatch in Charged Pockets:** Inside pockets rich in ionized residues (`Arg`, `Lys`, `Asp`, `Glu`), continuum `RF` pre-filtering diverges from exact `PME` electrostatics, inflating secondary PME rejections.
5. **GCI Hysteresis Without $B$-Replica Exchange (*Ross et al. JCTC 2017*):** First-order-like cooperative wetting creates bimodal $P(N|B)$ and non-monotone inversions (`13–15` inversions in CRY1/AN139 and KL101) unless adjacent $B$ windows exchange configurations.
6. **Direct Explanation of the `csbrt` 44-Edge EV-A71 A/B Result (`docs/hparam_sweep_handoff.md`):**
   - **Pre-equilibrated bound frames remove the GCMC delta:** Both `on` and `off` arms started from Loch-equilibrated medoid structures. In **Ross et al. (*JCTC* 2020, Table 5)** across **314 FEP edges**, $\mu VT$ GCMC (`RMSE = 1.03 ± 0.05 kcal/mol`) and standard fixed-$N$ $NPT$ (`RMSE = 1.00 ± 0.04 kcal/mol`) were **statistically indistinguishable** when starting structures were properly solvated!
   - **Missing H-REX (`replica_exchange: false`) left non-water seed noise dominant:** Free-leg `on - off` differences (where *neither* arm runs GCMC!) equalled bound-leg differences, and between-arm shifts tracked within-arm seed ranges ($\rho = 0.60$). Both `FEP+` (*Ross 2020; 2023*) and `GrandFEP` (*Hui & de Groot 2026*) pair GCMC with **H-REX / REST2** because GCMC cannot cross torsional or side-chain barriers.
   - **OpenMM–Python–CUDA context sync overhead (`3.12 h` vs `1.01 h`):** Unlike monolithic Desmond `FEP+` (`<20%` overhead), modular OpenMM + `Loch` halts MD every GCMC batch to sync coordinates and push context parameter updates, costing `~3x` wall time. Staging `hparam_sweep_handoff.md` to **enable H-REX first without GCMC** is therefore optimal.

---

## 4. Key Benchmarks & Verified Verbatim Quotes

1. **Ross, Bruce Macdonald, Cave-Ayland, Cabedo Martinez & Essex (*J. Chem. Theory Comput.* 2017, 13, 6373–6381; DOI: `10.1021/acs.jctc.7b00738`; PMCID: `PMC5729546`):**
   > "However, acceptance rates without the application of biased moves can be low, resulting in large variations in the observed water occupancies. Here, we show that replica-exchange of the chemical potential significantly reduces the variance of the GCMC data... Replica-exchange GCMC is also found to substantially increase the precision of standard state water binding free energies as calculated with grand canonical integration, which has allowed us to address a missing standard state correction."

2. **Melling, Samways, Ge, Mobley & Essex (*J. Chem. Theory Comput.* 2023, 19, 1050–1062; DOI: `10.1021/acs.jctc.2c00823`; PMID: `36692215`):**
   > "Grand canonical Monte Carlo (GCMC) is a simulation technique that avoids this issue by attempting the insertion and deletion of water molecules within a given structure. The approach is constrained by low acceptance probabilities for insertions in congested systems, however. To address this issue, here, we combine GCMC with nonequilibrium candidate Monte Carlo (NCMC) to yield a method that we refer to as grand canonical nonequilibrium candidate Monte Carlo (GCNCMC), in which the water insertions and deletions are carried out in a gradual, nonequilibrium fashion... We find that not only is the efficiency of the water sampling improved by GCNCMC but that it also results in increased sampling of ligand conformations in a protein binding site, revealing new water-mediated ligand-binding geometries that are not observed using alternative enhanced sampling techniques."

3. **Ge, Wych, Samways, Wall, Essex & Mobley (*J. Chem. Theory Comput.* 2022, 18, 1359–1381; DOI: `10.1021/acs.jctc.1c00590`; PMID: `35148093`):**
   > "Our results suggest both BLUES and grand enhance water sampling relative to normal MD and grand is more robust than BLUES, but also that water sampling remains a major challenge for all of the methods tested."

4. **Headline RBFE & Water-Placement Quantitative Benchmarks (`[Quantitative Summaries]`):**
   - **Ross et al. (*JCTC* 2020, `10.1021/acs.jctc.0c00660`, 314 edges):** $\mu VT$ GCMC `RMSE = 1.03 ± 0.05 kcal/mol` vs standard $NPT$ `RMSE = 1.00 ± 0.04 kcal/mol` overall; multi-`kcal/mol` hysteresis eliminated specifically on buried water-displacement edges.
   - **Ross et al. (*Commun. Chem.* 2023, 6, 222, `10.1038/s42004-023-01019-9`):** Curated `FEP+` (GCMC + REST) benchmark median `RMSE = 1.08 kcal/mol` vs `0.85 kcal/mol` experimental floor; remaining outliers driven by protein side-chain/loop gating and protomer/pose flips.
   - **Hui & de Groot (*JCTC* 2026, `10.1021/acs.jctc.6c00593`, `GrandFEP`):** On 8 buried-water targets, `GrandFEP` (GCMC + REST2 + TFMC) reached **`RMSE = 0.92 kcal/mol`** and Water-swap MC + REST2 + TFMC reached **`0.95 kcal/mol`**, matching `FEP+` (**`0.86 kcal/mol`**) vs standard `OpenFE` (**`1.60 kcal/mol`**).
   - **Nittinger et al. (*JCIM* 2018, 58, 1625, `WarPP`):** Empirical static geometry recovered **`~80%` of conserved crystal waters within `1.0 Å` in `<1 s`** across ~1,500 complexes (~20,000 waters) — the static baseline dynamic GCMC networks must outperform via cooperativity and induced fit.
