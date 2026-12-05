# gcmc_fep_deck

RIKEN widescreen PowerPoint (`results/gcmc_fep_deck.pptx`), PDF (`results/gcmc_fep_deck.pdf`), and 150 dpi slide PNGs (`results/render/slide-01.png` to `slide-15.png`) built under `PUB-PPTX-1..6` and `PUB-TOK-1..7` of `/home/ben/code/shared/lib/publishing/PUBLISHING_RULES.md`.

## 2026-12-06 Synchronization

- Synchronized slide `s01` title with `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/gcmc_fep_paper/templates/gcmc_fep_paper.md.tmpl` and updated `s01` agenda with `{{snum:sXX}}` tokens for all 15 slides (`s02` to `s15`).
- Replaced stale draft readings on `s02`, `s06`, `s07`, and `s13` against upstream `claims.json` registrations (`AB_G3` refuted tracking baseline replicate spread, `AB_G2` unresolved over 6 edges, `AB_D2` paired Spearman change at 2.5 ns matching zero, `AB_C4` refuted against `0.0` with MBAR errors positively ranking cycle-closure error, `EF_M1` and `SW_M1` null-match shares, and adjudicated GCI pilot `GCI_M3`).
- Added deck-local `config/claims.toml`, `config/constants.toml`, and `config/typed_ok.toml` covering the newly adjudicated GCI B-exchange (`gci_regime_diagnostic`), GCI hyperparameter calibration (`gci_hyperparam_calibration`), and EV-A71/CRY1 site consistency (`ev71_gcmc_consistency`) experiments.
- Added content slides `s14` (`GCI B-exchange and calibration`) and `s15` (`EV-A71 and CRY1 site consistency`) with verified live tokens and figures.
