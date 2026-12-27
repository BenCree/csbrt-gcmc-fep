# DECK_FIGURES_PARITY_PASS

Pre-registered parity requirement: at least 95% of content slides s02 to s22 show zero conflicting hardcoded numbers, card-row swaps, or prose defects between build_slide_figures.py and tokens.tsv/slides_blueprint_16.toml.

binomial_count = 0.619, 95% CI [0.3844, 0.8189] over 21 slide_id(s); claimed range [0.95, 1]: REFUTED. the exact 95% Clopper-Pearson CI [0.3844, 0.8189] for the share = 0.619 (13 of 21 slide_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.383 against 0.5), 21 independent slide_id(s), nothing resampled lies OUTSIDE the claimed range [0.95, 1]

System cry1_cry2_deck_figure_token_parity; 21 rows, level real; data audit_all_21: data/audit_all_21.csv

Two-panel figure over 21 observations from data/audit_all_21.csv (21 slide_id(s)). Panel a: frequency histogram of audit_all_21.parity_ok (boolean) with uniform reference line. Panel b: running average vs number of observations (1 to 21) with claimed value/bounds, final estimate, and shaded 95% CI band.
