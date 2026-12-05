# Known Water-Network Protein Systems — Workstation Benchmark Suite

Turnkey, **`mamba`-managed** setup and ClaimCheck benchmark suite for validating **Loch CUDA GCMC**, **volume-invariant Grand Canonical Integration (GCI)**, and **relational/dynamic hydration-network quantification** (`relational_hydration_network.py`) on gold-standard experimental water-network systems.

---

## Standing Dependency Rule (`mamba`-First)

All scientific, structural, protonation, forcefield, and trajectory dependencies (`sire=2026.1.0`, `loch=2026.1.0`, `somd2=2026.1.0`, `biosimspace=2026.1.0`, `openmm=8.4.0`, `cuda-version=12.8` toolchain, `ambertools`, `parmed`, `pdb2pqr`, `propka`, `rdkit`, `gemmi`, `biopython`, `mdtraj`, `mdanalysis`, `pymbar`, `scipy`, `seaborn`) are specified in [`environment-workstation.yml`](environment-workstation.yml) and installed **exclusively via `mamba`**. `pip` is invoked only with `--no-deps -e ./csbrt` so `pip` never overwrites `mamba` packages.

---

## Two-Command GPU Workstation Runbook

```bash
# 1. Install Miniforge3 (if absent) + create & verify the mamba `csbrt` environment
bash benchmarks/setup_workstation.sh

# 2. Run the full 6-seed CUDA GCMC + Newtonian MD ClaimCheck benchmark suite
bash benchmarks/run_workstation_benchmarks.sh --profile workstation
```

Available `--profile` modes:
- `workstation` *(default)*: Full GPU benchmark on `CUDA` (`n = 6` independent seeds $\times$ `500` Loch GCMC cycles = `1.0 ns` + `500,000` GCMC attempts/seed per system, plus `n = 3` $\times$ `1.0 ns` ghost-free Newtonian MD for kinetic residence survival).
- `quick`: Rapid GPU verification (`n = 3` seeds $\times$ `60` GCMC cycles; ~5–8 min on an RTX-class workstation GPU).
- `static-preflight`: Zero-GPU validation (`~3 s` on any laptop/login node) executing `BM-01`, `BM-02`, and `BM-03`.

---

## Benchmarked Systems & ClaimCheck Hypotheses (`BM-01` – `BM-06`)

| ID | System & PDB | Experimental / Literature Anchor | Hydration Regime & ClaimCheck Test |
| :--- | :--- | :--- | :--- |
| **`BM-01`** | **EV-A71 2A + `x7259a`** (`2,500` Loch GCMC frames) | OpenBind EV-A71 2A; McClendon et al., *JCTC* **2009**, 5, 2486; Siemers & Bondar (`Bridge2`), *JCIM* **2021**, 61, 2998 | Quantifies pairwise $\phi_{ij}$, Mutual Information $I(s_i;s_j)$, `<2.0 Å` label-split hoppers vs. cooperative H-bond pairs, 3-body synergy $II(i;j;k)$, and the `HS005–HS003` multi-water bridge blindspot. |
| **`BM-02`** | **Mammalian CRY1 (`7DLI`)** | Miller et al., *PNAS* **2021**, 118, e2026191118 (`2.20 Å` X-ray) | Repairs the `11.43 Å` `WFAGSSN` serine-loop gap via Chain C Kabsch graft, restores `Trp399` (`W399-out`) clearance from `KL001`, extracts blind Chain C secondary-pocket waters (`C:693`, `C:721`), and quantifies pocket `TWN` cyclic water rings (`R3..R6`). |
| **`BM-03`** | **Standard-State GCI Isotherm** | Ross et al., *JACS* **2015**, 137, 14930 vs. **Ross et al., *JCTC* 2017, 13, 6373 (`PMC5729546`)** | Verifies exact sphere-radius invariance ($r=4\text{ Å}$ vs. $r=6\text{ Å}$) of $\Delta G^\circ_{\mathrm{bind}}(N^*=2) = -9.40\text{ kcal/mol}$, eliminating Ross 2015's $+2.9\text{ kcal/mol}$ volume drift. |
| **`BM-04`** | **BPTI (`5PTI`, `1.00 Å` X-ray/Neutron)** | Ross et al., *JACS* **2015**, 137, 14930; Denisov et al., *Nat. Struct. Biol.* **1996**, 3, 505 | **(4A)** De novo Loch CUDA GCMC vs. unenhanced MD rehydration from `0/4` dry cavities (`W122` + `W111–W113`).<br>**(4B)** Relational topological separation of the 3-water pore wire `W111–W112–W113` ($\langle d_{\mathrm{WW}}\rangle_{W112} \ge 1.3$) vs. isolated dipole-locked `W122` ($\langle d_{\mathrm{WW}}\rangle \le 0.05$) at matched $p_i \approx 1$.<br>**(4C)** Ghost-free Newtonian MD decoupling internal water survival from picosecond-exchanging crystal surface waters. |
| **`BM-05`** | **HEWL Lysozyme (`2VB1`, `0.65 Å` X-ray)** | Wang et al., *Acta Cryst. D* **2007**, 63, 1254; Samways et al., *JCIM* **2020**, 60, 4436 | Tests scaling from 1 water (`W122`) $\to$ 3 waters (`W111–W113`) $\to$ **4-water buried H-bond channel** (`Tyr53–Ile55–Leu56–Gln57–Trp63–Ser91`) via de novo Loch CUDA GCMC (`recall@1.4 Å >= 0.75`). |
| **`BM-06`** | **Apo MUP-I (`1MUP`)** | Qvist et al., *JACS* **2008**, 130, 10345; Ross et al., *JACS* **2015**, 137, 14930 | **Negative / specificity control:** verifies Loch CUDA GCMC keeps the occluded hydrophobic $\beta$-barrel pocket sub-bulk ($\rho / \rho_{\mathrm{bulk}} < 0.35$). |

---

## Outputs

Compact, Git-friendly ClaimCheck reports are written to `docs/benchmarks/`:
- `docs/benchmarks/known_water_network_benchmarks_static_preflight.{md,json}` (pre-verified on CPU)
- `docs/benchmarks/known_water_network_benchmarks_workstation.{md,json}` (generated when run on the GPU workstation)
