# Paper draft notes

`gci_loch_paper.tex` merges `docs/gci_implementation_report.tex`, `docs/gci_preliminary_results.tex` and
`docs/water_analysis_comparison.tex` into one methods/validation manuscript. Build:
`cd docs/paper && pdflatex gci_loch_paper.tex` (run twice). Figures come from `docs/figures/`.

It was fact-checked against the three source reports by a Fable advisor review; the draft was
revised against that review. Items deliberately **not** resolved (red `[...]` markers in the PDF):

1. Authors and affiliations.
2. Citation for the original CRY1/AN139 study report (the "published" N*, dF, recall/precision).
3. Citation for Loch.
4. Verify Eq. 2 (dF_bind) verbatim against Ross et al. 2015, eq. 19 (ln N! and volume terms). It is written as implemented in `gci_analyse.py`.
5. The 6-replica CRY1/KL101 campaign results (N* per replica, mean dF with Student-t interval). The scripts (`combine_replicas.py`) are in the repo; the output is not. Remove the claim if it cannot be added.
6. Data deposition details.
7. Reference details (Ross 2015, Samways 2020, Adams 1974/1975, Eastman 2017) were written from memory; verify before submission.

Analyses a referee would ask for and that are not done: uncertainty on the GCI re-analysis (block/bootstrap over
checkpoints); a monotonicity ablation (port with/without the monotone fit, at fixed N); a ghost-handling ablation
for the clustering; the AN139 titration curve and dF(N) for all N; a GPU performance number; a replicate floor
from more than two Loch replicas.

Source-report inconsistencies corrected in the draft: the 2.4 kcal/mol monotonicity effect (source pointed at the
wrong table rows, and the two rows differ in more than monotonicity); "1000x more MD" is 1250x; "three new scripts" lists five
files; "statistically indistinguishable" engines rests on n=2; "identical above occupancy 0.4" does not hold at cuts
0.60-0.70 in the figure; B_equil agreement is closed-form, not a validation.
