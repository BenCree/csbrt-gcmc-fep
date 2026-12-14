# Stage-2 and Stage-4 Tokenized Manuscript and LaTeX Bundle (`cry1_cry2_water_lead_paper`)

Directory: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_paper`

This Claimcheck publishing experiment (`PUB-PIPE-1..4`, `PUB-TOK-1..7`, `PUB-PROSE-1..6`, `PUB-VIS-1..7`, and `PUB-TEX-1..5` in `/home/ben/code/shared/lib/publishing/PUBLISHING_RULES.md`) compiles the Markdown manuscript (`results/cry1_cry2_water_lead_paper.md`), self-contained LaTeX source (`results/latex/cry1_cry2_water_lead_paper.tex`), four-pass compiled PDF (`results/cry1_cry2_water_lead_paper.pdf`), and submission tarball (`results/cry1_cry2_water_lead_paper_latex.tar.gz`) from the Stage-1 atomic story structure in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_atoms`.

## Owner Confidentiality Clearance Record (`PUB-PIPE-4`)

The project owner cleared the `cry1_fad` nanocarbon and cryptochrome library on `2026-11-28` in `/home/ben/code/projects/targets/cry1_fad/README.md` ("it's not confidential anymore so do what you need", Ben, `2026-11-28`). All manuscripts, figures, PDFs, and LaTeX tarballs remain local to `paros` (`ben@172.19.6.94`) and `thira` without external upload.

## Six-Line Pre-Run Lab-Book Entry (Registered 2026-12-14 Before First Build)

1. **Question**: Does the cryptochrome and GCMC manuscript resolve every printed token, exclude typed numbers, fit word limits, and compile in four LaTeX passes without undefined references?
2. **Files, rows, and independent units**: Inputs read `atom_claims.tsv` and ten upstream `results/claims.json` files; outputs audit keys (`key`), numbers and sections (`section`), `16` prose fixtures (`fixture`), and `16` bundle checks (`record_id`).
3. **Method and choices**: Shared `/home/ben/code/shared/lib/publishing/build_paper.py` and `/home/ben/code/shared/lib/publishing/texlib.py` emit Markdown and LaTeX from one template, compiled in `mktemp -d` via `pdflatex` and `bibtex`.
4. **Controls**: Eight planted prose defects (`WLP_PV_K1`) paired with eight clean token fixtures (`WLP_PV_R1`), plus eight corrupted bundle twins (`WLP_BUNDLE_K1`), guard against permissive or reject-all checkers.
5. **Units**: Document-integrity columns (`resolves`, `from_token`, `within`, `detected`, `flagged`, `bundle_ok`, `accepted`) are dimensionless `0` or `1` binary indicators over their resampling units.
6. **Cost**: Two-core local CPU execution in `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_paper` takes under `2` minutes (`0.00 GPU-h`).
