# cry1_cry2_circadian_assay_prereg (`F6a`)

Pre-registered, blinded, RCSB-PDB-only 16-slot wet-lab circadian assay staging package (`0.00 GPU-h`, CPU-only) for the 12 nominated CRY1/CRY2 ITbM leads, `KL001`/`SHP656` co-crystal positive controls, and 2 top-ranked extras (`8 CRY1 + 8 CRY2`, clearing Guard 6 `N >= 8` per isoform).

**No wet-lab assay outcomes are recorded or fabricated here.** Pre-registered post-wet-lab hypotheses for `Per2-dLuc`, `CRY1-FLAG3`, DSF/SPR, and X-ray co-crystal WA1/WA2 verification reside in `context.pending.toml` (`family = "wetlab_panel"`).

## Panel Composition (16 Unique Compound-Isoform Slots)

All source rows are read directly from `deliverables/cry1_cry2_paper_deck_and_data_2026-12-23.zip` (read-only). Every slot references a deposited RCSB PDB structure (`7DLI` for CRY1, `7V8Z` for CRY2) and excludes all 6 entries in `quarantined_non_pdb_6.csv`.

- **CRY1 (`cry1_7dli`, 8 slots):** `ITBM_13188`, `ITBM_12395` (Pareto dual leads), `ITBM_05169`, `ITBM_07761`, `ITBM_31109` (network, ProLIF-mimic, and labile-replacement probes), `ITBM_12774`, `ITBM_14823` (simulated MD bridges), and `KL001` (X-ray positive control).
- **CRY2 (`cry2_7v8z`, 8 slots):** `ITBM_04960` (Pareto dual lead), `ITBM_12687`, `ITBM_06939`, `ITBM_33046` (network, ProLIF-mimic, and labile-replacement probes), `ITBM_09932` (simulated MD bridge), `ITBM_12844` (Pareto rank 4 extra), `ITBM_11103` (CRY2 ProLIF-mimic rank 2 extra), and `SHP656` (X-ray positive control).

## Reproduction & Verification

```bash
snakemake -n && snakemake -c1
python3 -m claimcheck.propose .
python3 -m claimcheck.validate . --check
python3 -m claimcheck.scrutiny . --check
python3 -m claimcheck.grading .
python3 /home/antigravity/BenCree/claimcheck/check_bestpractices.py --paper multi_agent_research --root .
python3 -m pytest -q tests
```

## Layout

- `scripts/stage_assay_panel.py` — stages `data/assay_panel_16.csv` and exposes `validate_assay_row` and `measure_coordinate_displacement_A`.
- `scripts/stage_controls.py` — stages `data/planted_bad_8.csv`, `data/clean_fixtures_8.csv`, and `data/random_null_24.csv`.
- `context.toml` — active staging declarations, integrity/control claims, belief graph (including 2 `untested` prospective wet-lab claims), and `[research]` metadata.
- `context.pending.toml` — pre-registered post-wet-lab validation claims (`family = "wetlab_panel"`).
- `research/plan.md` & `research/subagents.jsonl` — orchestrator plan and disjoint wave-1 subagent delegation records.
