# Stage 5: 16-Slide RIKEN Simple Technical English Deck and Deliverable Data Packets (`cry1_cry2_water_lead_deck`)

Directory: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_deck`

This Claimcheck publishing experiment (`PUB-PIPE-1` to `PUB-PPTX-6` in `/home/ben/code/shared/lib/publishing/PUBLISHING_RULES.md`) pre-registers the 16-slide widescreen RIKEN presentation and bottom-explained deliverable PNG packets for the CRY1, CRY2, and AN139 FAD-pocket water campaign. Snakemake `rule stage_only` adjudicates the 16-slide blueprint and two-sided `8+8` slide checker controls now via Claimcheck. Prospective post-GPU rendered-PPTX claims sit verbatim in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_deck/context.pending.toml`. Building `results/cry1_cry2_water_lead_deck.pptx` awaits all four Phase II GPU production tables (`holo_sim_tasks_50.csv`, `fad_gci_tasks_48.csv`, `cry1_poses_mace_vs_uma.csv`, and `champion_gcmc_24_runs.csv`).

## Owner Confidentiality Clearance Record (`PUB-PIPE-4`)

The project owner cleared the `cry1_fad` nanocarbon and cryptochrome library on `2026-11-28` in `/home/ben/code/projects/targets/cry1_fad/README.md` ("it's not confidential anymore so do what you need", Ben, `2026-11-28`). All slides, rendered PNGs, and packets stay local to `paros` (`ben@172.19.6.94`) and `thira` without external upload.

## Six-Line Pre-Run Lab-Book Entry (Registered 2026-12-10 Before Execution)

1. **Question**: Does the 16-slide RIKEN deck resolve every claim key uniquely, print every number from a token, and satisfy 25-word ASD-STE100 and layout rules?
2. **Files, rows, and independent units**: Staged tables audit 16 blueprint slides (`data/blueprint_slides_16.csv`, unit `slide_id`) and 16 fixtures (`fixture`), while rendered tables audit keys, numbers, and slides.
3. **Method and choices**: Shared `/home/ben/code/shared/lib/publishing/build_atoms.py` and `/home/ben/code/shared/lib/publishing/build_deck.py` compile `config/slides_blueprint_16.toml` onto `/home/ben/code/shared/lib/publishing/templates/riken_widescreen_template.pptx`, followed by headless PDF and 150 dpi PNG rendering.
4. **Controls**: Two-sided fixtures in `config/planted.toml` test 8 planted style, token, and layout defects (`WLD_BP_K1`) alongside 8 clean token-only slides (`WLD_BP_C1`) and a 16-slide Gaussian null (`WLD_BP_RC1`).
5. **Units**: Blueprint and document-integrity variables (`blueprint_and_ste_ok`, `detected`, `flagged`) use `boolean`, word and token totals use `count`, and Gaussian noise is dimensionless (`1`).
6. **Cost**: Local single-core CPU execution on `paros` takes under 20 minutes (`0.35 CPU-h` planned budget, `0.00 GPU-h`, zero SLURM jobs).

## Upstream Verdict Dependencies and Deliverable Outputs

| Artifact or dependency | Absolute path | Role |
|---|---|---|
| Shared RIKEN template | `/home/ben/code/shared/lib/publishing/templates/riken_widescreen_template.pptx` | Widescreen `13.333 x 7.50 in` RIKEN slide template (`SHA-256: b1e0ce44837ff9a853291226ad375083db0177b2e319d4c937227a79a1df7523`) |
| Stage 1 upstream table and verdicts | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_holo_water_f1/data/holo_sim_tasks_50.csv`, `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_holo_water_f1/results/claims.json` | 22.5 ns holo GCMC+MD refilling, OpenMM `grand` parity, and CRY1/CRY2 water F1 (`TP`, `FP`, `FN`, `TN`) |
| Stage 2 upstream table and verdicts | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_fad_gci_titrations/data/fad_gci_tasks_48.csv`, `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_fad_gci_titrations/results/claims.json` | 48-task 36-window coupled GCI titrations across restraint, boundary-wall, and site-conservation contrasts |
| Stage 3 upstream table and verdicts | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_mace_uma_interactions/data/cry1_poses_mace_vs_uma.csv`, `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_mace_uma_interactions/results/claims.json` | Charge-aware `MACE-POLAR-1M` and `UMA` wet/dry interactions, 3-body `LOWO`, and 26-residue `LORO` profiles |
| Stage 4 upstream table and verdicts | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_itbm_water_leads/data/champion_gcmc_24_runs.csv`, `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_itbm_water_leads/results/claims.json` | CRY1 and CRY2 Top-10 lists, 24 x 27.5 ns dual-isoform champion runs, and 13-crystal CRY1 benchmark |
| 16-slide blueprint | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_deck/config/slides_blueprint_16.toml` | Tokenized ASD-STE100 16-slide specification (`<= 25` prose words/sentence, zero typed numbers) |
| Staged blueprint figure | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_deck/figures/stage5_blueprint_token_budget.png` | Nature 183 mm scatter plot of slide prose word count versus resolved token count across `s01` to `s16` |
| Built PowerPoint and verdicts | `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_deck/results/cry1_cry2_water_lead_deck.pptx`, `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_deck/results/claims.json` | Final adjudicated widescreen RIKEN deck and Claimcheck document-integrity verdicts |

## Blueprint Staging and Claimcheck Commands

```bash
cd /home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_deck
PYTHONDONTWRITEBYTECODE=1 /home/ben/miniforge3/envs/flow-windows/bin/python -m pytest tests -q -p no:cacheprovider
CLAIMCHECK_PY=/home/ben/miniforge3/envs/flow-windows/bin/python /home/ben/miniforge3/envs/snakemake/bin/snakemake -n stage_only
CLAIMCHECK_PY=/home/ben/miniforge3/envs/flow-windows/bin/python /home/ben/miniforge3/envs/snakemake/bin/snakemake -c1 stage_only
PYTHONPATH=/home/ben/code/claimcheck /home/ben/miniforge3/envs/flow-windows/bin/python -m claimcheck.grading . --check
PYTHONPATH=/home/ben/code/claimcheck /home/ben/miniforge3/envs/flow-windows/bin/python -m claimcheck.scrutiny .
```
