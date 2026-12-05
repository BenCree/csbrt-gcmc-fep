# ClaimCheck Pre-Registration, Experimental/MD Benchmark Specification & Large-Run Execution Manual

**Branch:** `claude/magical-noether-ich1wi`  
**Orchestrator:** [`csbrt/src/csbrt/submit_large_benchmark_campaign.sh`](../csbrt/src/csbrt/submit_large_benchmark_campaign.sh)  

---

## 1. Why ClaimCheck Organization Is Essential Here

Recent scientific claim-verification benchmarks (**CLAIMCHECK** / OpenReview claim-grounding, **SciFACT**, and **AVeriTeC**) identify four recurring failure modes in computational science reporting — each of which has already surfaced in earlier iterations of this project:

| ClaimCheck Principle | Project Failure Mode It Prevents | Concrete Control Enforced Here |
| :--- | :--- | :--- |
| **1. Atomic Claim Decomposition & Explicit Boundary Conditions** | Conflating "in-window GCMC resampling during FEP" with "GCMC pocket water placement vs. dry solvation" (`docs/hparam_sweep_handoff.md`), or running `PROFILE=smoke` (3 frames) on CRY1 receptors. | Every hypothesis (`CC-01`..`CC-10`) specifies exact receptor construct, loop/rotamer state, sphere $(x,y,z,R)$, ghost buffer, and full schedule (`2,500` frames / `5 ns` per window). |
| **2. Ground-Truth Anchoring Against Independent Expt OR Verified MD Data** | Measuring hydrated GNINA docking against the *same MD medoid frame* that generated the waters ($-0.31\text{ \AA}, p=0.028$ circular gain vs. $+0.04\text{ \AA}, p=0.56$ against independent X-ray crystal; Notebook 08). | Every simulation is anchored against **independent experimental data** (X-ray waters incl. blind NCS chains, ITC/BLI $K_D$, OpenBind $\mathrm{p}K_{\mathrm{D}}$) **and/or verified external MD/FEP benchmarks** (`grand` 12-rep baseline, Rowan 52-edge XTAL $\Delta\Delta G$). |
| **3. Effect Size vs. Empirical Replicate-Noise Floor (`G3`/`C1` Rule)** | Trusting formal single-run MBAR errors ($0.069\text{ kcal/mol}$) when true seed-to-seed spread is $5\times$ larger ($0.33\text{ kcal/mol}$), or claiming cross-engine equivalence on $n=2$ replicas. | Independent unit of inference is **always the independent seed replica** ($n=6$ for GCMC/GCI with Student-$t_{df=5}=2.571$; $n=3$ for REX-FEP), never correlated trajectory frames. |
| **4. Tri-Valued Verdicts With Explicit Abstention (`SUPPORTED` / `REFUTED` / `ABSTAIN`)** | Forcing a binary "GCMC failed" conclusion when baseline seed noise or missing H-REX made the experiment statistically unresolvable. | Pre-registered **Abstention (`ABSTAIN`)** rules trigger automatically whenever confidence intervals straddle both zero and the minimum scientifically meaningful effect size, or when validity gates (overlap $<0.03$, curve inversions $>10$, missing parquets) fail. |

---

## 2. Pre-Registered ClaimCheck Matrix (`CC-01` – `CC-10`)

### Block A — Engine Parity & Grand Canonical Integration (GCI) Validation (`Paper 1`)

| Claim ID | Atomic Claim & Boundary Conditions | Benchmark Anchor (Verified MD / Expt) | Literature Basis | Discriminator & Tri-Valued Verdict Rule | Ready Script / Command |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`CC-01`** | **Loch GPU GCMC reproduces `grand` CPU hydration sites** on CRY1/AN139 ($r=10\text{ \AA}$, 10 ns, $n \ge 6$ Loch reps vs. $n=12$ `grand` reps, Kabsch $C_\alpha$-aligned, ghost-excluded). | **Verified MD** (`grand` 12-rep archive) **+ Expt X-ray** (9 pocket crystal waters). | Samways et al., *JCIM* **2020**, 60, 4436; Ross et al., *JCTC* **2020**, 16, 6061. | **SUPPORTED:** Cross-engine Tanimoto & NN distance 95% CI overlaps within-engine replicate floor *and* X-ray recall $\ge 0.90$ at $1.5\text{ \AA}$.<br>**REFUTED:** Cross-engine offset exceeds replicate 95% CI by $>0.5\text{ \AA}$.<br>**ABSTAIN:** $n_{\mathrm{Loch}} < 4$. | `csbrt/src/csbrt/compare_water_sites.py` |
| **`CC-02`** | **Volume-invariant standard-state GCI (`Ross 2017`) resolves radius sensitivity & matches reference network $\Delta G^\circ_{\mathrm{bind}}$** on CRY1/AN139 ($r=4\text{ \AA}$, 36 windows). | **Verified MD/GCI** (`grand` archived CRY1/AN139 logs; published $N^*=2, \Delta G=-9.40\text{ kcal/mol}$). | Ross et al., *JACS* **2015**, 137, 14930; **Ross et al., *JCTC* 2017, 13, 6373 (`PMC5729546`)**. | **SUPPORTED:** `Ross 2017` $k_{\mathrm{B}}T[N(B_N-B_{\mathrm{equil}})-\int\langle N\rangle\mathrm{d}B]$ gives $N^* = \mathrm{round}(\langle N\rangle(B_{\mathrm{equil}}))$ and agrees within $\pm 1.2\text{ kcal/mol}$ (and block-bootstrap 95% CI) of reference.<br>**ABSTAIN:** $>10$ curve inversions or CI width $>2.5\text{ kcal/mol}$.<br>**REFUTED:** Outside $\pm 1.2\text{ kcal/mol}$ with converged monotone curve. | `csbrt/src/csbrt/benchmark_gci_ross2017.py` |

---

### Block B — Relational & Dynamic Hydration Networks vs. Binary Occupancy (`Paper 1 / Paper 2`)

| Claim ID | Atomic Claim & Boundary Conditions | Benchmark Anchor (Verified MD / Expt) | Literature Basis | Discriminator & Tri-Valued Verdict Rule | Ready Script / Command |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`CC-03`** | **Relational network metrics ($I_{ij}$ Mutual Information, $\phi_{ij}$, multi-water H-bond wires & `TWN` cyclic polygons) separate congeneric ligands better than 1-body binary occupancy** across the 32-ligand $\times$ 6-replica EV-A71 2A series (192 runs, 480k frames). | **Verified MD** (192 audited EV-A71 Loch runs; binary baseline $P(\text{between}>\text{within}) = 0.547$, LORO $= 12.5\%$). | McClendon et al., *JCTC* **2009**, 5, 2486; Siemers & Bondar (`Bridge2`), *JCIM* **2021**, 61, 2998; Jeoung et al. (`TWN-FG`), *J. Cheminform.* **2026**, 18, 60. | **SUPPORTED:** 95% ligand-bootstrap CI of $\Delta P(\text{between}>\text{within}) > +0.02$ *and* $P_{\mathrm{joint}} \ge 0.60$.<br>**REFUTED:** 95% CI of $\Delta P < 0$.<br>**ABSTAIN:** 95% CI straddles $[0, +0.02]$. | `csbrt/src/csbrt/relational_hydration_network.py series` |
| **`CC-04`** | **Pocket water-network cohesion (total relational MI / `TWN` ring persistence / keystone wire centrality) correlates with experimental binding affinity** across the 32 EV-A71 pyrrolidine inhibitors. | **Expt Biophysical Affinity** (OpenBind EV-A71 2A experimental $\mathrm{p}K_{\mathrm{D}}$ dataset, $n=32$). | Darby et al., *JACS* **2019**, 141, 15818 (1,400-fold SiaP $K_D$ shift); Krimmer et al., *J. Med. Chem.* **2016**, 59, 10530 (50-fold TLN affinity from polygonal water hoods). | **SUPPORTED:** $|\rho_{\mathrm{Spearman}}| \ge 0.35$ with 2,000-permutation $p < 0.05$ (BH-FDR $q < 0.05$ for regional tests).<br>**REFUTED:** $n \ge 25, |\rho| < 0.15, p > 0.40$.<br>**ABSTAIN:** Intermediate effect underpowered at $n=32$. | `csbrt/src/csbrt/relational_hydration_network.py series --experimental-csv` |
| **`CC-05`** | **Equilibrium site occupancy is decoupled from kinetic water residence time ($\tau_{\mathrm{res}}$)** in post-GCMC ghost-free Newtonian MD (`20 ns x 3 reps` seeded from Loch medoids). | **Verified Newtonian MD** + **Expt NMRD scaling** (surface `10–50 ps` vs. trapped `ns–µs` at equal $p_{\mathrm{eq}} \approx 1$). | Halle, *Phil. Trans. R. Soc. B* **2004**, 359, 1207; Denisov et al., *Nat. Struct. Biol.* **1996**, 3, 505; Laage & Hynes, *Science* **2006**, 311, 832. | **SUPPORTED:** Sites with matched high occupancy ($p_i \ge 0.80$) span $\ge 10\times$ difference in $\tau_{\mathrm{res}}$ reproducibly across 3 MD seeds.<br>**REFUTED:** $\tau_{\mathrm{res}}$ is monotonic in $p_i$ ($|\rho| > 0.90$, span $<3\times$).<br>**ABSTAIN:** Buried waters do not exchange within 20 ns ($\tau_{\mathrm{res}} > 20\text{ ns}$ lower bound reported). | Ghost-free `make_dynamics` burst from `production-final.rst7` |

---

### Block C — Mammalian CRY1 Dual-Pocket Hydration Discovery & Experimental Validation (`Paper 2`)

| Claim ID | Atomic Claim & Boundary Conditions | Benchmark Anchor (Verified MD / Expt) | Literature Basis | Discriminator & Tri-Valued Verdict Rule | Ready Script / Command |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`CC-06`** | **De novo Loch GCMC recovers conserved crystallographic water networks in BOTH the CRY1 Primary (FAD) Pocket and Secondary (CLOCK:BMAL1) Pocket** starting from dry (`keep_waters: false`), dual-loop-repaired `7DLI` (`WFAGSSN` Chain C graft + `W399-out` Chain A rotamer; $n=6$ reps $\times$ 10 ns). | **Expt X-ray (`7DLI`, 2.20 Å):**<br>1. *FAD wire:* `HOH A:628, 689, 699, 657, 660`<br>2. *Secondary pocket:* `HOH A:602`, `A:650–688–676`, **plus blind `7dli.cif` Chain C interior waters `C:693` & `C:721`**. | Miller et al., *PNAS* **2021**, 118, e2026191118 (`7DLI`); Michael et al., *PNAS* **2017**, 114, 1560 (`5T5X`); Nittinger et al., *JCIM* **2018**, 58, 1625 (`1.0–1.5 Å` X-ray benchmark). | **SUPPORTED:** Mean recall $\ge 0.80$ within $1.5\text{ \AA}$ (including blind `C:693`/`C:721` recovery in Secondary Pocket) across 6 replicas, exceeding random-placement null ($p < 0.01$).<br>**REFUTED:** Recall $< 0.50$ at $2.0\text{ \AA}$.<br>**ABSTAIN:** Ghost pool depletes or $C_\alpha$ RMSD $>2.5\text{ \AA}$. | `prepare_cry1_dual_pocket.py` $\to$ `run_cry1_full_fad.yaml` / `submit_gci_campaign.sh` |
| **`CC-07`** | **CRY1 isoform/clinical mutations & selective ligands measurably rewire pocket hydration thermodynamics ($\Delta G^\circ_{\mathrm{bind}}(N)$ & relational $I_{ij}$):**<br>*(a)* Secondary Pocket: WT CRY1 ($K_D=65\text{ nM}$) vs. `R293H` (shrunk pocket) & `CRY2-2M G43A/N46S` ($K_D=344\text{ nM}$).<br>*(b)* FAD Pocket: `KL101` (`W399-out` CRY1-selective) vs. `TH301` (`W399-in` CRY2-selective) & `KL201` (`6LUE` water-bridged). | **Expt BLI / ITC / DSF / POVME:**<br>• Fribourgh et al. BLI $K_D$ (`65 nM` vs `344 nM` vs `1.2 µM`)<br>• Gül et al. POVME pocket contraction in `R293H`<br>• Hirota/Miller `6KX6`, `6KX7`, `6LUE`, `7D19` X-ray structures. | Fribourgh et al., *eLife* **2020**, 9, e55275; Parico et al., *PNAS* **2020**, 117, 17912; Gül et al., *JBC* **2020**, 295, 17187; Miller et al., *Nat. Chem. Biol.* **2020**, 16, 676. | **SUPPORTED:** Mutant/ligand shift in $\Delta G^\circ_{\mathrm{bind}}(N^*)$ or `HOH 628–689` / `HOH 650–688–676` wire persistence exceeds Student-$t$ 95% CI across $n=6$ replicas (loops unrestrained!).<br>**REFUTED:** Difference within replica noise ($|\Delta| < \text{CI}_{95}$) despite converged monotone GCI curves.<br>**ABSTAIN:** Non-monotone GCI curve or unconverged loop flips. | `submit_large_benchmark_campaign.sh --stage b2-cry1-dual-pocket` |

---

### Block D — Staged Hamiltonian REX & Water-Aware RBFE Benchmark (`Paper 3`)

| Claim ID | Atomic Claim & Boundary Conditions | Benchmark Anchor (Verified MD / Expt) | Literature Basis | Discriminator & Tri-Valued Verdict Rule | Ready Script / Command |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`CC-08`** | **Enabling SOMD2 Hamiltonian Replica Exchange (`REX=true`, `randomise_velocities=true`, `num_lambda=11` or `16`) shrinks seed-to-seed $\Delta\Delta G$ noise and restores adjacent-window overlap** on diagnostic EV-A71 edges ($n=3$ reps). | **Internal Physics Gates + Pre-REX Baseline** (median rep range $0.33\text{ kcal/mol}$; 29/52 edges with overlap $<0.03$; 4 edges shifting $4\text{–}12\text{ kcal/mol}$). | Ross et al., *Commun. Chem.* **2023**, 6, 222; Hui & de Groot (`GrandFEP`), *JCTC* **2026** (`10.1021/acs.jctc.6c00593`). | **SUPPORTED:** Minimum adjacent-window overlap $\ge 0.10$ on all non-`x7317a` edges *and* median replicate range drops below $0.25\text{ kcal/mol}$ (with non-identical velocities verified).<br>**REFUTED:** Overlap remains $<0.03$ or rep range $\ge 0.33\text{ kcal/mol}$.<br>**ABSTAIN:** GPU OOM or incomplete parquets (`< num_lambda`). | `submit_large_benchmark_campaign.sh --stage b3-fep-sweep` |
| **`CC-09`** | **Separating (i) Loch endpoint water placement vs. fresh `tleap` solvation from (ii) active in-window GCMC resampling:** Loch pre-equilibrated waters improve $\Delta\Delta G$ over fresh solvation on hydration-sensitive edges, whereas active in-window GCMC matches Loch-seeded no-GCMC at $3\times$ higher cost. | **3-Arm Paired Control** (`fresh_solv` vs. `loch_seeded_nowater` vs. `loch_seeded_gcmc`, $n=3$ REX reps each) **+ Rowan XTAL $\Delta\Delta G$**. | **Ross et al., *JCTC* 2020, 16, 6061 (Table 5: 314 edges, $\mu VT$ GCMC `1.03` vs NPT `1.00 kcal/mol`)**; Wahl & Smieško, *JCIM* **2019**, 59, 754. | **SUPPORTED (Endpoint placement):** $|\Delta\Delta G_{\text{loch}} - \Delta\Delta G_{\text{fresh}}| > \text{rep range}$ and reduces error vs Rowan/Expt on water-bridged edges.<br>**SUPPORTED (In-window equivalence):** $|\Delta\Delta G_{\text{gcmc}} - \Delta\Delta G_{\text{loch}}| \le \text{rep range}$ on $\ge 75\%$ of edges.<br>**ABSTAIN:** Stage `CC-08` baseline noise $>0.30\text{ kcal/mol}$. | `summarise_fep_hparam_sweep.py` + `make_fep_manifest.py --bound-frame preparation` |
| **`CC-10`** | **Full 52-edge EV-A71 REX-SOMD2 network achieves chemical accuracy ($\le 1.1\text{ kcal/mol}$ RMSE) against BOTH verified Rowan XTAL FEP and experimental $\mathrm{p}K_{\mathrm{D}}$** (32 ligands, 21 cycles, $n=3$ REX reps). | **Verified External FEP** (`rowan_results_per_edge_wide.csv`, 52 XTAL edges) **+ Expt Affinity** (32-compound EV-A71 $\mathrm{p}K_{\mathrm{D}}$ CSV). | Ross et al., *Commun. Chem.* **2023**, 6, 222 (`FEP+` median RMSE `1.08 kcal/mol` vs `0.85 kcal/mol` expt floor); Xu, *JCIM* **2019**, 59, 4720. | **SUPPORTED:** All completed legs pass `frame_check` ($<10^{-6}\text{ \AA}$) + parquet completeness + overlap $\ge 0.05$; median cycle closure $<0.60\text{ kcal/mol}$; ligand $\Delta G$ RMSE $\le 1.15\text{ kcal/mol}$ vs Expt and $\le 0.80\text{ kcal/mol}$ vs Rowan.<br>**REFUTED:** Converged network (overlap $\ge 0.10$) gives Expt RMSE $>1.50\text{ kcal/mol}$.<br>**ABSTAIN:** Network disconnected by failed interior $\lambda$ windows. | `submit_large_benchmark_campaign.sh --stage b4-fep-full52` $\to$ `compare_to_rowan.py` |

---

## 3. Turnkey Execution Sequence on the GPU Cluster

```bash
# 1. Pull this branch and lock CSBRT_SYNC=0 (until merged into main)
cd $HOME/csbrt-gcmc-fep
git fetch origin && git checkout claude/magical-noether-ich1wi
export CSBRT_SYNC=0

# 2. Preview the entire 5-stage campaign (submits nothing)
bash csbrt/src/csbrt/submit_large_benchmark_campaign.sh --stage all --dry-run

# 3. Run Stage 0 (repairs CRY1 7DLI WFAGSSN loop + W399-out rotamer & extracts blind Chain C X-ray waters)
bash csbrt/src/csbrt/submit_large_benchmark_campaign.sh --stage preflight --execute
srun --gres=gpu:1 --pty bash csbrt/src/csbrt/preflight_fep.sh

# 4. Run Stage B1 immediately on login/CPU node (0 GPU-hours: ClaimCheck CC-03 & CC-04 on 192 EV-A71 runs)
bash csbrt/src/csbrt/submit_large_benchmark_campaign.sh --stage b1-ev71-relational --execute \
  --ev71-root $HOME/cry/project_2/runs/ev71-density-series \
  --exp-csv   $HOME/cry/project_2/openbind_ev71_2a_pyrrolidine_benchmark_release/experimental_affinities.csv

# 5. Launch CRY1 Dual-Pocket GCMC/GCI (Stage B2) and Staged REX-FEP Sweep -> 52-Edge Network (Stages B3 -> B4)
bash csbrt/src/csbrt/submit_large_benchmark_campaign.sh --stage b2-cry1-dual-pocket --execute --batch 12 --partition <P> --account <A>
bash csbrt/src/csbrt/submit_large_benchmark_campaign.sh --stage b3-fep-sweep       --execute --batch 4  --partition <P> --account <A>
bash csbrt/src/csbrt/submit_large_benchmark_campaign.sh --stage b4-fep-full52      --execute --batch 12 --partition <P> --account <A>
```

---

## 4. Mandatory Post-Run Artifact Verification Gates (Never Trust Exit Code 0)

1. **Free-leg & bound-leg frame registration (`CC-08..CC-10`):** Every `<edge>/setup/fep_preparation.complete.json` must record `frame_check.bound_centroid_offset_angstrom < 1e-6` and `frame_check.free_centroid_offset_angstrom < 1e-6`.
2. **Parquet completeness & REX engagement:** `python -m csbrt.audit_fep_network $RUNS --glob 'rex-*'` must report `11/11` (or `16/16`) `energy_traj_*.parquet` files per leg, `~500` `"Mixing replicas"` entries in `runner.stdout.log`, and non-identical $\Delta\Delta G$s across `rep1..rep3`.
3. **GCI ghost-buffer & SHA-256 checkpoint integrity (`CC-02`, `CC-07`):** `gci_analyse.py` and `benchmark_gci_ross2017.py` re-hash every window's output via `validate_recorded_outputs()` and verify `ghost_pool > 0` across all 625 cycles.
