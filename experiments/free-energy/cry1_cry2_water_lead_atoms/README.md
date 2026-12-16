# Stage-1 Story Structure and Atomic Claim Ledger (`cry1_cry2_water_lead_atoms`)

Directory: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_atoms`

This Claimcheck Stage-1 publishing experiment (`PUB-PIPE-1..4` and `PUB-ATOM-1..6` in `/home/ben/code/shared/lib/publishing/PUBLISHING_RULES.md`) compiles the atomic story structure for the mammalian `CRY1`, `CRY2`, and `AN139` FAD-pocket hydration, screened continuum cavity-dipole Loch sampling, coupled `36`-window apo and holo GCI titration, polarizable versus fixed-charge water bridging, `ITBM` water-lead packing ablation, unrestrained top-6 assay-lead dynamics, and retrospective `csbrt` RBFE benchmarks.

## Owner Confidentiality Clearance Record (`PUB-PIPE-4`)

The project owner cleared the `cry1_fad` nanocarbon and cryptochrome library on `2026-11-28` in `/home/ben/code/projects/targets/cry1_fad/README.md` ("it's not confidential anymore so do what you need", Ben, `2026-11-28`). All story ledgers, manuscripts, decks, and archives remain local to `paros` (`ben@172.19.6.94`) and `thira` without external upload.

## Six-Line Pre-Run Lab-Book Entry (Registered 2026-12-14 Before First Build)

1. **Question**: Does every atom in the cryptochrome and GCMC story structure resolve uniquely to its upstream `claims.json`, fit section word caps, and close on agreeing claims?
2. **Files, rows, and independent units**: Inputs read `25` upstream `results/claims.json` files (including defense experiments `E1..E6` and EV-A71 replicate diagnostics); outputs audit atoms (`data/claim_refs.csv`, `data/closing.csv`, unit `atom`), sections (`data/sections.csv`, unit `section`), and `16` fixtures (`atom`).
3. **Method and choices**: Shared `/home/ben/code/shared/lib/publishing/build_atoms.py` requires exact claim-ID matching without prefix fallback and keeps `CRY1` and `CRY2` claims unpooled across `11` story atoms.
4. **Controls**: Eight planted defective claim references (`WLA_K1`, `data/planted_bad_refs.csv`) and eight clean claim references (`WLA_R1`, `data/planted_clean_refs.csv`) provide two-sided resolver verification.
5. **Units**: Each output column (`resolves`, `status_as_expected`, `within`, `agrees`) records a dimensionless `0` or `1` indicator averaged over its declared resampling unit.
6. **Cost**: Single-core local CPU execution in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_atoms` takes under `30` seconds (`0.00 GPU-h`).
