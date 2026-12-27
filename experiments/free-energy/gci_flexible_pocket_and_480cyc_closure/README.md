# gci_flexible_pocket_and_480cyc_closure (Experiment F4)

CPU staging, Guard-8 RTX 4090 budgeting, rigid sphere-offset recovery, and 8+8 validator controls for two coupled GCMC/GCI experiments. **No GPU simulation outputs are fabricated or included**; post-GPU hypotheses are pre-registered in `context.pending.toml` (`family = "gci_f4"`).

## Experiment Design & Empirical RTX 4090 Budget

- **Arm 4B (`data/cry1_flex_16.csv`, `data/cry2_flex_16.csv`):** Flexible-sidechain `Trp399` (CRY1 `6KX4`, `7DLI`) and `Trp417` (CRY2 `4I6E`, `7EJ9`) vs rigid-pocket `44-win x 100-cyc` active-wall GCI REX (`8 + 8 = 16` pairs, **32 tasks**). Empirical rate at `k = 6` packed on RTX 4090: `2.15 GPU-h/task` -> **68.80 GPU-h** (~2.9 d on 1x 4090, ~17.2 h on 4x, ~8.6 h on 8x).
- **Arm 4A (`data/hyst_480cyc_32.csv`):** Bidirectional wet/dry `44-win x 480-cyc` SPO-GCMC hysteresis closure across EV-A71 `HS001` (16 tasks), CRY1 `7DLI` (8 tasks), and CRY2 `7V8Z` (8 tasks) (**32 tasks**). Empirical rate at `k = 4` packed on RTX 4090: `5.00 GPU-h/task` -> **160.00 GPU-h** (~6.7 d on 1x 4090, ~1.7 d on 4x, ~20.0 h on 8x).
- **Controls (`data/planted_gci_bad_8.csv`, `data/clean_gci_fixtures_8.csv`, `data/wall_offset_ka_8.csv`):** Deterministic validator refuses 8 of 8 planted defects (permeable leak, duplicate seed, 25-cyc mislabeled as 480, quarantined non-PDB, wrong `k_packed`, 36-window count, low clearance, corrupt SHA-256), accepts 8 of 8 clean fixtures, and recovers 8 rigid 3D sphere offsets centered at `+2.50` angstrom.

Strictly deposited RCSB PDB entries are permitted for CRY1/CRY2 (`6KX4, 7D0M, 6KX5, 6KX6, 6KX7, 6LUE, 7D19, 7D1C, 7DLI, 7WVA, 4I6E, 7D0N, 4I6G, 4MLP, 6KX8, 7EJ9, 7V8Y, 7V8Z`). Zero quarantined non-PDB structures are staged.

## Quick Start

```bash
snakemake -n
snakemake -c1
python3 -m claimcheck.validate . --check
python3 -m claimcheck.scrutiny . --check
python3 -m claimcheck.grading .
python3 /home/antigravity/BenCree/claimcheck/check_bestpractices.py --paper multi_agent_research --root .
pytest -q tests
```

## Key Files

- `Snakefile` — portable staging and `claimcheck` adjudication workflow.
- `context.toml` — active CPU staging/control declarations, `[belief]` graph (`supersedes` + `untested` prospective claims), and `[research]` schema.
- `context.pending.toml` — pre-registered post-GPU claims (`family = "gci_f4"`).
- `cluster/LAUNCH_4090.md` — exact `jobreg.py submit` and `launchcheck --after 60 --early` commands for Arms 4B and 4A.
- `research/plan.md`, `research/subagents.jsonl` — `comparison`-tier multi-agent plan and 4 disjoint Wave-1 subagent logs.
- `tests/test_gci_flex_and_480cyc.py` — invariant and schema verification suite.
