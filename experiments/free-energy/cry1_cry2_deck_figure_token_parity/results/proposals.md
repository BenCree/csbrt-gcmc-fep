# Open Questions and Proposed Experiments: cry1_cry2_deck_figure_token_parity

Directory: `/home/antigravity/BenCree/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_deck_figure_token_parity`  
Questions: 0 open (3 answered, 3 total)

## Q_REFUTED_DECK_FIGURES_PARITY_PASS [refuted]

**Question**: Claim `DECK_FIGURES_PARITY_PASS` (binomial_count) was refuted: the exact 95% Clopper-Pearson CI [0.3844, 0.8189] for the share = 0.619 (13 of 21 slide_id(s) pass, 0 dropped as missing; exact two-sided binomial p = 0.383 against 0.5), 21 independent slide_id(s), nothing resampled lies OUTSIDE the claimed range [0.95, 1]. What follow-up experiment tests the cause or revised hypothesis?

**Proposed experiment** (lead_researcher, 2026-12-27T07:11:19Z): Remediate all 8 failing slides in cry1_cry2_water_lead_deck and rebuild v2: (1) s04 draw_s04 L1079 and L1081 replace hardcoded r=0.99 and r=0.81 with dynamically computed Pearson/Spearman correlations or token-injected values matching BM_PLA_UMA (0.95); (2) s05 draw_s05 L1158 replace 'BRD4 intact' with accurate worsening label inside padded xlim; (3) s06 draw_s06 L1302-L1304 replace hardcoded bar([0, 1], [0.45, 0.80]) and text labels with HSP_STD1 (0.46) and HSP_P1 (0.91) read directly from tokens/claims; (4) s08 draw_s07 L1553, L1554, L1587, L1588 replace '0.00 bulk leak', '0.00 leak', '0 leak', and 'monotonic' with live low_b_vals/drop_vals matching DLI_WALL_LEAK (0.12) and DLI_COUP_DROP (-0.10); (5) s10 draw_s09 L1694 change hardcoded 52 deg dipole cone to token-bound 35 deg matching s09 CD_CONE_DEG, and L1692 bind uniform acceptance 0.008% to a resolved token or clarify against s09 E1_SCREENED_MEAN (0.152%) and E1_CAVITY_MEAN (0.091%); (6) s18 blueprint/tokens L149 reconcile E4_CRY1_OCC_MEAN (0.84) with plotted draw_s17 L2331-L2343 CRY1 refill bars (0.94 hydrated, 0.88 dry); (7) s20 draw_s19_dihedrals_and_affinity L2509 change hardcoded phi SD 3.2 deg to token TRP_PHI_SD (4.65 deg) and L2557 change rho=-0.17 to token TRP_LORO_RHO (-0.07) with matching correlation symbol; (8) s22 draw_s20 L2728 move CRY1 7DLI lead ITBM_14823 (SDF L516) from row2 to row1, restore CRY2 7V8Z lead ITBM_00155 (SDF L517, rendered L2701) into row2, and revise slides_blueprint_16.toml L363 removing ', and please test these.'.
**Expected cost**: 0.00 GPU-h (~20 min CPU)

```toml
[[relationships]]
id = "DECK_V2_PARITY_PASS"
x = "audit_all_21_v2.parity_ok"
y = "audit_all_21_v2.parity_ok"
kind = "value"
method = "binomial_count"
claimed_range = [0.85, 1.0]
resampling_unit = "slide_id"
```

## Q_BELIEF_1_deck_ready_for_external_talk_depends_on_figure_script_parity [open_assumption]

**Question**: Untested belief assumption `deck_ready_for_external_talk --depends_on--> figure_script_parity` (status: assumed). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:11:20Z): Enforce figure-script parity as a mandatory pre-export CI gate in cry1_cry2_water_lead_deck Snakefile (running scripts/audit_slide_figures.py on every rebuild) and confirm zero slide-to-figure numeric or isoform-row contradictions before issuing external talk decks.
**Expected cost**: 0.00 GPU-h (~20 min CPU)

```toml
[[relationships]]
id = "DECK_V2_CROSS_SLIDE_CONE_OK"
x = "audit_all_21_v2.cone_parity_ok"
y = "audit_all_21_v2.cone_parity_ok"
kind = "value"
method = "binomial_count"
claimed_range = [0.85, 1.0]
resampling_unit = "slide_id"
```

## Q_BELIEF_2_deck_v2_rebuilt_from_tokens_is_validated_against_token_ledger [open_assumption]

**Question**: Untested belief assumption `deck_v2_rebuilt_from_tokens --is_validated_against--> token_ledger` (status: untested). What experiment and registered claim would test it?

**Proposed experiment** (lead_researcher, 2026-12-27T07:11:20Z): After applying the 8 slide-level fixes in build_slide_figures.py and slides_blueprint_16.toml, rebuild deck v2 and re-run audit_slide_figures.py to promote context.pending.toml claims (DECK_V2_PARITY_PASS, DECK_V2_CROSS_SLIDE_CONE_OK, DECK_V2_ISOFORM_CARD_ROW_OK) and verify 21/21 pass.
**Expected cost**: 0.00 GPU-h (~20 min CPU)

```toml
[[relationships]]
id = "DECK_V2_ISOFORM_CARD_ROW_OK"
x = "audit_all_21_v2.isoform_card_ok"
y = "audit_all_21_v2.isoform_card_ok"
kind = "value"
method = "binomial_count"
claimed_range = [0.85, 1.0]
resampling_unit = "slide_id"
```
