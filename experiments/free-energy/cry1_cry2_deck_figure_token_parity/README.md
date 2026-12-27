# cry1_cry2_deck_figure_token_parity

Live CPU parity audit (`0.00 GPU-h`) comparing `cry1_cry2_water_lead_deck` primary sources (read-only):

- `../cry1_cry2_water_lead_deck/results/tokens.tsv`
- `../cry1_cry2_water_lead_deck/config/slides_blueprint_16.toml`
- `../cry1_cry2_water_lead_deck/scripts/build_slide_figures.py`
- `../cry1_cry2_water_lead_deck/results/slide_figs/arm_b_per_ligand_paired.csv`

across all 21 content slides (`s02` through `s22`).

## Workflow

```bash
snakemake -n
snakemake -c1
python3 -m claimcheck.validate . --check
python3 -m claimcheck.scrutiny . --check
python3 -m claimcheck.grading .
python3 /home/antigravity/BenCree/claimcheck/check_bestpractices.py --paper multi_agent_research --root .
pytest -q tests
```

## Components

- `scripts/check_fig_tokens.py` (`sa_fig_tokens`): Shared AST/regex figure-to-token parity detectors plus 8 planted defective fixtures (`data/planted_fig_drift_8.csv`) and 8 clean token-bound fixtures (`data/clean_fig_fixtures_8.csv`).
- `scripts/audit_slide_figures.py`: Library mapping PNG basenames in `slides_blueprint_16.toml` to AST `draw_*` functions in `build_slide_figures.py`, logging exact line numbers and literal snippets, plus `--combine` creating `data/audit_all_21.csv` with a seeded standard normal null column.
- `scripts/audit_s02_s11.py` (`sa_audit_s02_s11`): Audits content slides `s02` to `s11` into `data/audit_s02_s11.csv`.
- `scripts/audit_s12_s22.py` (`sa_audit_s12_s22`): Audits content slides `s12` to `s22` into `data/audit_s12_s22.csv`.
- `context.pending.toml`: Pre-registers prospective deck-v2 parity rebuild claims (`DECK_V2_PARITY_PASS`, `DECK_V2_CROSS_SLIDE_CONE_OK`, `DECK_V2_ISOFORM_CARD_ROW_OK`).

## Real Defects Detected

The automated audit passes 13 of 21 slides and honestly refutes `DECK_FIGURES_PARITY_PASS`, flagging real discrepancies on `s04` (hardcoded `r=0.99` and `r=0.81` vs `BM_PLA_UMA`), `s05` (`BRD4 intact` label contradicting worsening RMSE), `s06` (hardcoded `[0.45, 0.80]` bars), `s08` (`0.00 leak` / `monotonic` labels vs `0.12` / `-0.10` tokens), `s10` (`52` deg dipole cone vs `s09` `35` deg token and untokenized `0.008%` acceptance literal), `s18` (`0.84` token vs plotted CRY1 refill bars), `s20` (`3.2` deg phi SD and `rho=-0.17` literals), and `s22` (`ITBM_14823` in CRY2 row, missing `ITBM-00155` card, and non-neutral plea phrasing).
