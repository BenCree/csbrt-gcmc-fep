# openfe_interleaved_spo_rbfe (F3)

Claimcheck multi-agent experiment directory specifying and staging **F3**: masked active-wall `SPO-GCMC` interleaved inside `OpenFE 1.10.0` HREX lambda windows with an adaptive lambda schedule targeting `BP4 >= 0.30` swap acceptance across two stages:

- **Stage 3A — Hsp90 `3RLP` retrospective rescue:** all 13 real `hsp90_kung` edges × 3 replicates = **39 tasks** (`156.0 GPU-h` at `2.5 ns/win`, `312.0 GPU-h` at `5.0 ns/win`), tracking `W903` clash/occupancy on `cmpd_13 -> cmpd_17` and initializing `22` lambda windows on the 2 ring-breaking edges (`cmpd_9 -> cmpd_7`, `cmpd_9 -> cmpd_8`).
- **Stage 3B — Prospective CRY1/CRY2 isoform-selectivity star maps:** 8 neutral PDB-only `CRY1` edges around `KL001` (`cry1_7dli`) + 8 neutral PDB-only `CRY2` edges around `SHP656` (`cry2_7v8z` / `cry2_7ej9`) = **16 edges × 3 replicates = 48 tasks** (`192.0 GPU-h` at `2.5 ns/win`, `384.0 GPU-h` at `5.0 ns/win`). Three shared dual-isoform Pareto leads (`ITBM_12395`, `ITBM_04960`, `ITBM_12844`) anchor direct cross-isoform ΔΔΔG comparisons.

> **No fabricated RBFE outputs:** This directory performs pre-GPU specification, staging, Guard-8 GPU-hour reconciliation, fail-closed control testing, and exact known-answer verification only. Post-GPU hypotheses are pre-registered in `context.pending.toml` under `family = "spo_hrex_f3"`.

## Layout

- `Snakefile` — portable Snakemake workflow using `importlib.util.find_spec("claimcheck")` (fallback `/home/ben/code/claimcheck`) and shared `claimcheck.workflow.RULES`.
- `context.toml` — pre-GPU datasets, UDUNITS-2 variables, controls, known answers, and `[belief]` graph (`interleaved_spo_hrex --supersedes--> static_s0_seeded_hrex`).
- `context.pending.toml` — pre-registered post-GPU Stage 3A and Stage 3B claims (`family = "spo_hrex_f3"`).
- `scripts/` — 5 disjoint generator/specification scripts owned by 5 Wave-1 subagents (`spec_hrex_spo_hook.py`, `stage_hsp90_39.py`, `stage_cry1_24.py`, `stage_cry2_24.py`, `stage_controls.py`).
- `data/` — 8 staged CSVs with zero empty or NaN cells.
- `cluster/LAUNCH_4090.md` — RTX 4090 `jobreg.py submit` and `claimcheck.launchcheck --after 60 --early` commands.
- `research/plan.md` & `research/subagents.jsonl` — persisted orchestrator-worker plan and 5 disjoint Wave-1 delegation records (`effort_tier = "complex"`).
- `tests/test_openfe_interleaved_spo_rbfe.py` — pytest verification suite.

## Reproduce & Verify

```bash
snakemake -n && snakemake -c1
python3 -m claimcheck.validate . --check
python3 -m claimcheck.scrutiny . --check
python3 -m claimcheck.grading .
python3 /home/ben/code/claimcheck/check_bestpractices.py --paper multi_agent_research --root .
pytest -q tests
```

## Multi-Agent Workflow

Follows `anthropic-multi-agent-research-v1` (`AGENTS.md`, `[research]` in `context.toml`) with 5 strictly disjoint Wave-1 writers (`sa_csbrt_hook`, `sa_hsp90_13edge`, `sa_cry1_8edge`, `sa_cry2_8edge`, `sa_controls`) and end-state adjudication through `claimcheck`.
