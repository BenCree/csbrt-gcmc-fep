# Project Status, Simulation Ledger, Hydration-Stability Code Audit & Research Roadmap

**Branch:** `claude/magical-noether-ich1wi`  
**Date:** 2026-12-02  

This directory consolidates the repository status review, complete simulation inventory, hydration-stability code audit, literature synthesis (with verified experimental benchmarks and verbatim quotes), and structural blueprints for discovering and quantifying dynamic/relational water networks in **EV-A71 2A** and **mammalian CRY1** (both the **Primary FAD Pocket** and **Secondary CLOCK:BMAL1 Pocket**).

---

## Contents of `docs/research/`

| Document | Scope |
| :--- | :--- |
| [`README.md`](README.md) *(this file)* | Git/code preflight traps, complete ledger of all 12 simulation campaigns run so far, simulations still to run, audit of hydration-network stability code in this repo, zero-GPU network experiments on existing EV-A71 data, and publication roadmap. |
| [`01_hydration_network_quantification_and_quotes.md`](01_hydration_network_quantification_and_quotes.md) | Beyond binary occupancy: 5 families of relational, cooperative, topological, energetic, and kinetic hydration-network descriptors; GCMC compatibility rules; experimental ITC/X-ray/NMRD/SPR datasets and verified verbatim quotes. |
| [`02_gcmc_methods_limitations_and_alternatives.md`](02_gcmc_methods_limitations_and_alternatives.md) | Methodological review of GCMC, GCNCMC, RE-GCMC, GCI (including Ross et al. 2017's volume-invariance correction to Eq. 19), 11-method comparison matrix, documented GCMC-FEP failure modes contextualising the 44-edge EV-A71 A/B campaign, and competing physics/ML approaches. |
| [`03_cry1_fad_pocket_and_lid_loop.md`](03_cry1_fad_pocket_and_lid_loop.md) | Mammalian CRY1 Primary (FAD) Pocket & `FFQQFF` Lid Loop (`7DLI`): exact 3-regime residue numbering map (`-2`, `-9`, `-15`), `TRP B 390` (`W399`) clashing-rotamer alert, 41 NCS artifact waters warning, buried water wire (`HOH A 628–689–699–657–670`), literature mutagenesis/potency data, and Loch GCMC/GCI sphere parameters. |
| [`04_cry1_secondary_pocket_and_serine_loop.md`](04_cry1_secondary_pocket_and_serine_loop.md) | Mammalian CRY1 Secondary Pocket & Serine Loop (`7DLI` / `5T5X` / `6OF7`): **critical unmodelled `WFAGSSN` serine-loop break (`PRO 37–VAL 38`)** and immediate `7dli.cif` Chain C graft remedy, 30-residue coordinate/mutagenesis map, BLI/FP $K_D$ benchmarks & verbatim quotes, blind crystal-water benchmark, and Loch `DUM:SPH` sphere parameters. |
| [`05_cry1_dynamics_and_supramolecular_mimicry.md`](05_cry1_dynamics_and_supramolecular_mimicry.md) | CRY1 conformational dynamics, `~1.9 MDa` supramolecular circadian complex interfaces (`FBXL3 W428`, `PER2 CBD` + interfacial $\mathrm{Zn}^{2+}$, `CLOCK PAS-B W362`, `BMAL1 TAD` $\alpha 22$ `CC` helix, autoinhibitory `Exon 10/11`), water-modulating small-molecule mimicry blueprints, and selective `Cα` restraint relaxation rules. |
| [`06_complete_bibliography_of_searched_papers.md`](06_complete_bibliography_of_searched_papers.md) | Complete indexed bibliography of all 61 primary papers searched across GCMC/GCI/GCNCMC, relational/topological/NMRD hydration networks, and mammalian CRY1 primary & secondary pockets. |
| [`07_indexed_quotes_and_proposed_experiments.md`](07_indexed_quotes_and_proposed_experiments.md) | Master index of the 19 provenance-grounded verbatim quotes (`Q-01..Q-19`, paired with [`docs/benchmarks/indexed_literature_quotes_dataset.json`](../benchmarks/indexed_literature_quotes_dataset.json)) and 8 concrete quote-driven simulation & wet-lab experimental proposals (`EXP-01..EXP-08`). |

---

## 1. Git Status & Five Pre-Flight Traps to Clear First

### Branch State
- `claude/magical-noether-ich1wi` is **ahead of `main` (`bca206b`)**, merging:
  1. `fix/fep-leg-frame-registration` (`7d23809`): fixes the silent free-leg coordinate-frame bug in `csbrt/src/csbrt/prepare_fep.py` (`build_leg_merge()` + `verify_leg_frame()`).
  2. `add-campaign-analysis-scripts` (`9c52a7c`): multi-replica GCI scripts (`combine_replicas.py`, `original_analysis.py`, `make_results_figures.py`) and water-analysis corrections.
  3. `docs/hparam_sweep_handoff.md` (`5e8a092`) + manuscript draft `docs/paper/gci_loch_paper.tex` (`4bb5a4f`).

### Five Critical Code & Structural Alerts Discovered in This Audit
1. **Cluster auto-sync trap (`CSBRT_SYNC`):** `submit_fep_edges.sh` and `docs/submit_rex_replicates.sh` sync scripts from `main` by default (`CSBRT_SYNC=1`, `CSBRT_SYNC_REF=main`). Until this branch is merged into `main`, always set `CSBRT_SYNC=0` (or `CSBRT_SYNC_REF=claude/magical-noether-ich1wi`) so `sync_pipeline.py` does not overwrite `prepare_fep.py` with pre-fix code.
2. **Unpinned CUDA sub-packages in `csbrt/src/csbrt/environment-fep.yml`:** The unified `csbrt/environment.yml` pins all four CUDA packages (`cuda-version=12.8`, `cuda-nvcc=12.8`, `cuda-nvvm=12.8`, `cuda-cudart-dev=12.8`), whereas `environment-fep.yml` only pins `cuda-version=12.8` and leaves `cuda-nvvm` unpinned and `cuda-nvcc` omitted — risking `CUDA_ERROR_UNSUPPORTED_PTX_VERSION (222)` if `automated-fep` is rebuilt.
3. **Ross et al. 2017 standard-state volume fix for GCI Eq. 2 (`gci_analyse.py` line 280):** `gci_analyse.py` implements Ross et al. (*JACS* 2015, Eq. 19): $k_{\mathrm{B}}T[N B_N - \ln N! - \int \langle N\rangle\,\mathrm{d}B] - N\mu_{\mathrm{hyd}}$. In Ross et al. (*JCTC* 2017, **13**, 6373, `PMC5729546`), the Essex group corrected a missing standard-state volume term in the 2015 formula, proving that matching to bulk solvent cancels $-\ln N!$ and introduces $-N k_{\mathrm{B}}T \ln(V_{\mathrm{GCMC}}/V^\circ)$:
   $$\Delta G^\circ_{\mathrm{bind}}(0 \to N) = k_{\mathrm{B}}T\!\left[N(B_N - B_{\mathrm{equil}}) - \int_{-\infty}^{B_N}\langle N\rangle(B)\,\mathrm{d}B\right]$$
   At $r = 4\text{ \AA}$, this shifts $\Delta G^\circ_{\mathrm{bind}}$ by $-2.18\text{ kcal/mol}$ ($N=2$) and $-2.83\text{ kcal/mol}$ ($N=3$), guarantees $N^* \approx \langle N\rangle(B_{\mathrm{equil}})$, and likely explains why `gci_analyse.py` did not match the earlier `grand` report's $N^*=2, \Delta F = -9.397\text{ kcal/mol}$.
4. **Unmodelled CRY1 Serine Loop (`WFAGSSN`) break between `PRO B 37` and `VAL B 38` (`recfinal_7dli_water*.pdb`):** PDB `7DLI` is **mouse CRY1 PHR** (Miller et al., *PNAS* 2021; *not* *Drosophila* CRY). `1_analyze_gap.py` grafted the FAD lid loop (`FFQQFF`, `395A–395F`) but missed an upstream **7-residue crystallographic gap (`W40-F41-A42-G43-S44-S45-N46`, `11.43 Å` C–N break)** numbered consecutively as `PRO 37 -> VAL 38` right over the Secondary Pocket, causing OpenMM minimization to form an unphysical covalent peptide bond across `11.43 Å`. **Fix:** `7dli.cif` **Chain C** resolves the entire `DPWFAGSSN` loop crystallographically (`0.534 Å` local pocket Cα RMSD) and can be grafted directly as `37A–37G` (see [`04_cry1_secondary_pocket_and_serine_loop.md`](04_cry1_secondary_pocket_and_serine_loop.md)).
5. **Rebuilt `TRP B 390` (`W399` gatekeeper) ring-flip clash & 41 NCS carryover waters (`recfinal_7dli_water*.pdb`):** Because `Trp399` was deposited as a `CB` stub in `7dli.cif` Chain B, initial apo prep rebuilt `TRP B 390` with an inward-clashing indole ring (`0.66 Å` from crystal `KL001`, `1.08 Å` from SDF `7dli`), whereas `7dli.cif` **Chain A** resolves the true CRY1 `"out"` rotamer. In addition, 41 waters (`HOH B 604..743`, `HOH C 601..727`) are unsuperposed NCS carryovers floating in bulk solvent (`129` `HOH A 601..729` waters are in the true aligned frame; see [`03_cry1_fad_pocket_and_lid_loop.md`](03_cry1_fad_pocket_and_lid_loop.md)).

---

## 2. Complete Ledger of All Simulations Run So Far

| # | System / Campaign | Engine & Protocol | Scale Executed | Status & Scientific Validity |
| :--- | :--- | :--- | :--- | :--- |
| **1** | **CRY1/AN139 reference hydration** (Ludovic/Cai archive) | CPU `grand` / OpenMM; UVT1 $\to$ 2 ns NPT $\to$ 0.5 ns UVT2 $\to$ 10 ns prod | **12 replicas** $\times$ 10 ns (120 ns MD, 6M GCMC moves) | **Valid baseline** (cluster tables in repo; raw DCDs external). |
| **2** | **CRY1/AN139 reference GCI titration** (archived) | CPU `grand`; 36 $B$-windows $\times$ (5 ns MD + 250k moves) | **2 spheres** ($4\text{ \AA}$, $7\text{ \AA}$) $\times$ 36 windows (360 ns MD) | **$4\text{ \AA}$ valid**; $7\text{ \AA}$ reused $4\text{ \AA}$ $\mu$ list ($B$ shifted $+1.68$). |
| **3** | **CRY1/AN139 Loch GPU parity & production** | GPU `Loch` / Sire / OpenMM; full Ludovic schedule + UVT diagnostics | **4 full replicas** (`rep6–9`, 40 ns prod) + 3 stability jobs | **Valid & audited** ($10^{-12}$ relative energy parity vs `grand`). |
| **4** | **CRY1 (`7DLI`) loop-modelled explicit-solvent MD** | Boltz-2 holo `FFQQFF` loop + PROPKA pH 7 + OpenFE `PlainMDProtocol` | **1 complex**, min $\to$ NVT $\to$ NPT $\to$ short demo prod | **Demo prep reference** (`protein_prep/outputs/`; carries `PRO 37–VAL 38` bond & `W399` rotamer artifacts). |
| **5** | **CRY1 (`6kx5`, `7d0m`, `7dli`) unified `csbrt` smoke runs** | OpenFold3 $\to$ Loch GCMC (`PROFILE=smoke`) + 2-window & null $A\to A$ FEP | **3 complexes** (3 frames each) + 2 test FEP edges | **Plumbing validation only** — *not* scientific trajectories. |
| **6** | **CRY1/KL101 Loch GCI — short dev sweep** | GPU `Loch`; 36 $B$-windows $\in [-30,-4]$, $r=4\text{ \AA}$, 27 ghosts, 4 ps + 4k moves/win | **1 sweep** $\times$ 36 windows (144 ps MD, 144k moves) | **Code-path demo only** (14 inversions, placeholder site). |
| **7** | **CRY1/KL101 Loch GCI — full production campaign** | GPU `Loch`; 36 $B$-windows $\times$ (5 ns + 250k moves); rerun at **100 ghosts** after 27-ghost drain | **1 clipped run** + **6 replicas $\times$ 36 windows** (**1.08 $\mu$s MD, 54M moves**) | **Sampling complete on cluster** ($N^*=5$), **but on placeholder coordinate** $(48.331, 57.025, 56.001)$ & outputs not yet in repo. |
| **8** | **EV-A71 2A pyrrolidine series GCMC hydration** | GPU `Loch`; full UVT1 $\to$ 2 ns NPT $\to$ 0.5 ns UVT2 $\to$ 10 ns prod ($r=10\text{ \AA}$, 45 ghosts) | **32 ligands $\times$ 6 replicas = 192 runs** (**1.92 $\mu$s prod MD, 480k frames, 136.3M moves**) | **100% Complete, audited (0 deviations), publication-ready** (`ev71_gcmc_validation_data/`). |
| **9** | **EV-A71 & CRY1 hydrated GNINA docking** | GNINA 1.3.2; dry vs medoid-waters vs conserved-waters + cross/flexible docking | **32 EV-A71 ligands** + **13 CRY1 ligands** | **EV-A71 complete** (proves circularity vs medoid: $-0.31\text{ \AA}$ medoid vs $+0.04\text{ \AA}$ crystal); CRY1 hosts were smoke-profile. |
| **10** | **EV-A71 52-edge SOMD2 FEP — initial launch (`2026-07-24`)** | SOMD2; 52 Rowan edges $\times$ 11 $\lambda \times 5\text{ ns}$ | **52 bound legs attempted** | **Failed (`PTX 222` CUDA mismatch)** + unfixed free-leg frame bug. |
| **11** | **EV-A71 SOMD2 FEP — no-REX baseline & 44-edge GCMC A/B** | SOMD2; baseline (`5 ns x 11 lambda`, 3 reps) + paired GCMC on/off A/B (`2.5 ns x 11 lambda`, 3 reps) | **51/52 baseline edges** + **44 edges $\times$ 2 arms $\times$ 3 reps = 264 edge-runs** (~14.5 $\mu$s MD) | **Inconclusive / confounded:** seed spread ($0.33\text{ kcal/mol}$) swamped GCMC; 29/52 edges lacked $\lambda$ overlap (no REX); no-REX velocities identical; check if pre-`2026-08-10` frame fix. |
| **12** | **EV-A71 REX & Hyperparameter Sweep** | `submit_fep_hparam_sweep.sh` / `submit_rex_replicates.sh` | **0 runs** (`--dry-run` only) | **Committed & ready to launch.** |

---

## 3. Audit: Is Hydration-Network Stability Code in This Repo?

**Short answer:** **Single-site, spatial-neighborhood, and GCI thermodynamic stability code IS in this repo**, and per-frame water-residue assignments (`assigned_water_residue`) are already saved — **but multi-body relational network stability (water–water H-bond graphs, mutual information / co-occupancy matrices, cyclic TWN rings, and continuous-MD residence times) is NOT yet implemented.**

### 3.1 What Already Exists in the Codebase
| Stability Dimension | Script & Function | Exact Metrics Computed & Saved |
| :--- | :--- | :--- |
| **Trajectory block-drift stability** | `csbrt/src/csbrt/ev71_density_sites.py` (`block_statistics`, `assign_sites`) | Splits 2,500 frames into 5 blocks (`block_occupancy`, `occupancy_block_standard_error`), positional jitter (`assigned_position_rmsf_angstrom`), relative density (`relative_to_bulk`), and saves per-frame `occupied` ($2500 \times M$), `assigned_water_residue` ($2500 \times M$), and `geometric_bridge` ($2500 \times M$) in `*-frame-site-series.npz`. |
| **1-water Protein–Water–Ligand bridge persistence** | `csbrt/src/csbrt/ev71_density_sites.py` (`bridge_statistics`, `water_hbonds_group`) | Per-site `water_protein_hbond_fraction`, `water_ligand_hbond_fraction`, and simultaneous `water_bridge_fraction` ($d_{\mathrm{DA}} \le 3.5\text{ \AA}$, $\angle\mathrm{DHA} \ge 150^\circ$; geometry-only N/O/S typing, single-water bridges only). |
| **Multi-replica repeatability, ICC & neighborhood merging** | `ev71_gcmc_validation_data/generator_scripts/analyze_ev71_consistency.py` & `analyze_ev71_replicate_averages.py` | Merges competing sites closer than $1.4\text{ \AA}$ into 17 non-overlapping neighborhoods; computes `ICC(1,1)`, BH-adjusted ANOVA $q$, between-ligand range / within-ligand replica range ratio, leave-one-replica-out classification, and 1,000-bootstrap cluster co-assignment. |
| **Thermodynamic multi-water network stability ($\Delta G_{\mathrm{bind}}(N)$)** | `csbrt/src/csbrt/gci_window.py`, `gci_analyse.py`, `combine_replicas.py` | Full $B$-ladder GCI integration yielding cooperative network binding free energy $\Delta F_{\mathrm{bind}}(N)$, optimal water count $N^*$, monotonicity violation audit, cumulative ghost-drain solvent-exposure diagnostic, and Student-$t$ 95% CIs across 6 replicas. |
| **Crystallographic recall/precision & B-factor comparison** | `csbrt/src/csbrt/water_network.py`, `water_sites.py`, `compare_water_sites.py` | Same-frame-constrained hierarchical clustering, Kabsch multi-chain crystal superposition, recall/precision/Tanimoto sweeps, and occupancy vs crystallographic B-factor correlation. |
| **Simulation / force-field stability & energy parity** | `handover/07_Stability_Diagnostics_and_Energy_Parity.ipynb`, `ev71_loch_common.py` | Direct OpenMM vs Sire/Loch single-point energy parity ($10^{-12}$), zero-interaction ghost-leakage audits, and post-move force guards. |

### 3.2 What Is Missing (High-Value Additions for Relational / Dynamic Network Quantification)
Because `*-frame-site-series.npz` and ghost-masked `*-raw.dcd` trajectories **already exist for all 192 EV-A71 runs**, you can add a single post-processing module (`csbrt/src/csbrt/relational_water_network.py`) to compute four relational descriptors **with zero new GPU hours on EV-A71** and apply the exact same module to **CRY1 FAD & Secondary Pockets**:

1. **Signed Co-Occupancy ($C_{ij}$) & Mutual Information ($I_{ij}$) Adjacency Matrices** *(directly from `occupied` in `*-frame-site-series.npz`, runs in seconds)*:
   - $C_{ij} = \langle s_i s_j \rangle - \langle s_i \rangle \langle s_j \rangle$ (positive = cooperative water pair arriving/leaving together; negative = mutually exclusive hopping pair).
   - $I(s_i; s_j) = \sum_{s_i,s_j \in \{0,1\}} P(s_i,s_j)\ln\frac{P(s_i,s_j)}{P(s_i)P(s_j)}$ + 3-body Interaction Information $I(s_i; s_j; s_k)$.
2. **Protonation-Aware Relational H-Bond Graphs (`Bridge2`-style)** *(from `*-raw.dcd` + `*-gcmc-ghosts.txt`)*:
   - Frame-by-frame graph $G_t = (V, E_t)$ including **water–water H-bonds** (currently omitted in `ev71_density_sites.py`!), protonation-aware donor/acceptor typing from `prmtop` charges/bonds, **$k$-water shortest-path wires** (`Residue–W1–W2–Ligand`), and **water-node betweenness centrality** ("keystone waters").
3. **Topological Water Networks (`TWN` Cyclic Polygons `R3–R6`) & Persistent Homology ($\beta_0, \beta_1$)** *(label-free, cutoff-free)*:
   - Count chordless 3-, 4-, 5-, and 6-membered H-bonded water/polar-atom rings per frame (`TWN` cohesion) + $\beta_1$ loop persistence barcodes, plus per-site **dipole orientational order** $|\langle \hat{\mu}_i \rangle| \in [0,1]$ (distinguishing locked structural bridges from rotationally frustrated cavity waters at identical occupancy).
4. **Post-GCMC Fixed-$N$ Newtonian Residence Times ($\tau_{\mathrm{res}}$) & Transition Flux ($T_{ij}$)**:
   - Seed a short (`10–20 ns`) standard ghost-free `NVT`/`NPT` MD run from each Loch medoid restart (`production-final.rst7`) to measure continuous survival correlation functions $C_i(t)$ and site-to-site exchange flux without GCMC teleportation artifacts.

---

## 4. Simulations Still to Run & Recommended Execution Order

### Track 1: Relational Hydration Networks & CRY1 Dual-Pocket Discovery (~120–280 GPU-h)
1. **Zero-GPU EV-A71 Relational Network Re-Analysis (0 GPU-h):** Run $C_{ij}$, $I_{ij}$, H-bond graph centrality, and `TWN` ring metrics across all 192 completed EV-A71 runs; test whether network-edge distances (`Frobenius` / `Laplacian spectral`) separate the 32 ligands and correlate with $\mathrm{p}K_{\mathrm{D}}$ or FEP variance better than binary occupancy ($54.7\%$).
2. **Prep Clean Mammalian CRY1 (`7DLI`) Receptor (~1 GPU-h):**
   - Graft resolved `WFAGSSN` serine loop (`37A–37G`) from `7dli.cif` Chain C + set `TRP B 390` (`W399`) to `7dli.cif` Chain A `"out"` rotamer + drop the 41 unaligned NCS `HOH B/C` waters.
   - Selectively unrestrain gating loops in `ev71_loch_common.py` (`SER 387–CYS 399` + `GLN 280–PHE 287` for FAD pocket; `ASP 36–LEU 46` + `GLY 97–ARG 100` for Secondary Pocket).
3. **CRY1 Secondary Pocket De Novo Hydration Discovery + GCI (~60–180 GPU-h, arrayed):**
   - **6 replicas $\times$ 10 ns Loch $\mu VT$ GCMC** (`DUM:SPH` at `(-10.624, 5.300, -21.215)`, `R = 10.0 Å`, 60–90 ghosts; ~12 GPU-h total) on apo WT CRY1 vs `R293H` / `CRY2-like 2M (G43A/N46S)` to map the **previously uncharacterized secondary-pocket water network** (`HOH A:602`, `C:693`, `C:721`, `A:650–688–676` triad, and `E382–N46` gate) and validate blind crystal-water recovery.
   - **36-window arrayed GCI titration** (`R = 8.0 Å` at `(-10.624, 5.300, -21.215)` or clustered `W362` subsite, 213 ghosts) to quantify $\Delta G^\circ_{\mathrm{bind}}(N)$ of the water network displaced by `CLOCK PAS-B W362` and `Exon 11`.
4. **CRY1 Primary FAD Pocket Hydration & GCI Paper Completion (~120–240 GPU-h, arrayed):**
   - **6 replicas $\times$ 10 ns Loch GCMC** (`(-5.50, 20.50, -30.50)`, `R = 10.0 Å`) across `apo` (`W399-out` vs `W399-in`), `KL001` (`7DLI`), `KL101` (CRY1-selective), `TH301` (CRY2-selective), and `TH129` (`7D19`) (~48–60 GPU-h) to map relational rewiring of the `HOH 628–689–699–657` `His355–Arg358–Gln289` wire.
   - Complete `docs/paper/gci_loch_paper.tex`: run 6-replica arrayed GCI on the clustered `HOH 628` (`His355/Asp387/Arg358`) buried site (or KL101 pocket site), expand AN139 Loch replicas to $n \ge 6$ (~8–12 GPU-h), apply Ross 2017 Eq. 2 + CPU bootstrap/monotonicity/ghost ablations.

### Track 2: EV-A71 Relative FEP Benchmark (`docs/hparam_sweep_handoff.md`, ~600–1,000 GPU-h)
1. **Preflight & `x7317a_to_x7427a` constraint check (~3 GPU-h):** Patch `environment-fep.yml`, verify `prepare_fep.py` hashes on cluster, purge pre-`2026-08-10` `.bss` setups, check VRAM for REX `num_lambda=11,16`, and run `docs/constraint_test.slurm` on `x7317a_to_x7427a`.
2. **Stage 1 Sweep — Quiet Seed Noise Without GCMC (~144–168 GPU-h):** 6–7 diagnostic edges $\times$ `rex={false,true}` $\times$ `num_lambda={11,16}` $\times$ 3 replicates (`--arms nowater`).
3. **Stage 2 Sweep — In-FEP GCMC vs Pre-Placed Loch Waters vs Fresh Solvation (~150–220 GPU-h):** Compare (i) fresh `tleap` solvation (`--bound-frame preparation`, no GCMC), (ii) Loch-equilibrated medoid waters (`--without-gcmc`), and (iii) active in-window GCMC (`--with-gcmc`, radii `6, 10 Å`) at the winning REX config.
4. **Full 52-Edge Rowan Network $\times$ 3 REX Replicates (~312–450 GPU-h per arm):** Execute `docs/submit_rex_replicates.sh` with `CSBRT_SYNC=0`, audit via `audit_fep_network.py`, fit 21 cycle closures, run `torsion_diagnostics.py`, and benchmark via `compare_to_rowan.py`.

---

## 5. Recommended Paper Strategy

- **Paper 1 (Fastest — Methods & Relational Hydration Validation, *JCIM* / *JCTC*):**
  Combine `docs/paper/gci_loch_paper.tex` (Loch GCI + clustering validation, corrected with Ross 2017 standard-state volume fix & CPU ablations) + the **completed 192-run EV-A71 hydration series upgraded with Relational Network Metrics ($C_{ij}$, $I_{ij}$, `Bridge2` centrality, `TWN` polygons)** showing how relational networks capture ligand-induced solvent rewiring that binary occupancy misses.
- **Paper 2 (Novel Biological & Drug-Design Discovery — Mammalian CRY1 Dual-Pocket Hydration & Ligand Mimicry, *JACS* / *PNAS* / *Chem. Sci.*):**
  First thermodynamic and relational water-network map of mammalian **CRY1's Primary FAD Pocket (`W399`/lid-loop gating) AND Secondary Pocket (`WFAGSSN` serine-loop gating, `CLOCK W362` & `Exon 11` mimicry)**, quantifying $\Delta G^\circ_{\mathrm{bind}}(N)$ of the displaced secondary-pocket triad (`HOH 650–688–676` / `A:602` / `C:693`) and FAD-pocket wire (`HOH 628–689–699`) to guide isoform-selective small-molecule design.
- **Paper 3 (Automated `csbrt` OpenFold3 $\to$ Loch GCMC $\to$ REX-SOMD2 RBFE Benchmark, *JCTC*):**
  Full 52-edge EV-A71 + CRY1 RBFE benchmark cleanly isolating endpoint GCMC water placement vs in-window GCMC resampling vs Hamiltonian REX.
