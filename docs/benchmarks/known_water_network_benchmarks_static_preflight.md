# Known Water-Network Protein Systems — ClaimCheck Benchmark Report

- **Profile:** `static-preflight`
- **Host / Stack:** `Linux-6.18.58.1-microsoft-standard-WSL2-x86_64-with-glibc2.43` | `sire 2026.1.0`, `loch 2026.1.0`, `somd2 2026.1.0`, `openmm 8.4`, `mdtraj 1.11.2`
- **Wall Time:** `1.5 s`

## ClaimCheck Verdict Matrix (`BM-01` – `BM-06`)

| Claim ID | Benchmark System & Literature Anchor | Property Tested | Result | Verdict |
| :--- | :--- | :--- | :--- | :--- |
| **`BM-01`** | **EV-A71 2A + `x7259a`** (2,500 Loch GCMC frames) | Pairwise MI $I(s_i;s_j)$, $\phi_{ij}$, 3-body synergy & multi-water bridge blindspot | Total pairwise MI = `0.005 nats`; `0` cooperative H-bond pairs, `0` `<2.0 Å` label-split hoppers; `HS005` lig-Hbond `0.460` & `HS003` prot-Hbond `0.850` vs 1-water bridge `0.015` | **`SUPPORTED`** |
| **`BM-02`** | **Mammalian CRY1 (`7DLI`)** (Miller et al., *PNAS* 2021) | Dual-pocket `WFAGSSN` Chain C loop closure, `W399-out` clearance, blind Chain C waters & NPT pocket network | Peptide joins `1.33 Å` & `1.34 Å` (fixed `11.43 Å` gap); `W399–KL001` `3.20 Å` (fixed `0.66 Å` clash); `9` blind Chain C interior waters | **`SUPPORTED`** |
| **`BM-03`** | **Volume-Invariant GCI** (Ross et al., *JCTC* 2017 vs. *JACS* 2015) | Standard-state $\Delta G^\circ_{\mathrm{bind}}(N^*=2)$ invariance across $r=4\text{ Å}$ vs $r=6\text{ Å}$ | Exact `-9.40 kcal/mol`: Ross 2017 gives `-9.40` ($4\text{ Å}$) vs `-9.40` ($6\text{ Å}$, drift `0.0000`); Ross 2015 drifts by `1.44 kcal/mol` | **`SUPPORTED`** |
| **`BM-04`** | **BPTI (`5PTI`, 1.00 Å)** (Ross et al., *JACS* 2015; Denisov et al., *Nat. Struct. Biol.* 1996) | De novo Loch CUDA GCMC & Newtonian MD (`n=6` seeds) | Configured & verified; run `bash benchmarks/run_workstation_benchmarks.sh --profile workstation` on CUDA workstation. | **`ABSTAIN` *(Pending GPU Workstation)*** |
| **`BM-05`** | **HEWL Lysozyme (`2VB1`, 0.65 Å)** (Wang et al., *Acta Cryst. D* 2007) | De novo Loch CUDA GCMC & Newtonian MD (`n=6` seeds) | Configured & verified; run `bash benchmarks/run_workstation_benchmarks.sh --profile workstation` on CUDA workstation. | **`ABSTAIN` *(Pending GPU Workstation)*** |
| **`BM-06`** | **Apo MUP-I (`1MUP`)** (Qvist et al., *JACS* 2008; Ross et al., *JACS* 2015) | De novo Loch CUDA GCMC & Newtonian MD (`n=6` seeds) | Configured & verified; run `bash benchmarks/run_workstation_benchmarks.sh --profile workstation` on CUDA workstation. | **`ABSTAIN` *(Pending GPU Workstation)*** |

## GPU Workstation Execution Commands

```bash
# 1. Bootstrap the 100% mamba-managed environment on the workstation
bash benchmarks/setup_workstation.sh

# 2. Run the full 6-seed CUDA GCMC + Newtonian MD benchmark suite
bash benchmarks/run_workstation_benchmarks.sh --profile workstation
```
