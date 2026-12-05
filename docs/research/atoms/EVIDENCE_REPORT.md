# Atomic claims from `docs/research/`: evidence report

Generated 2026-12-04. `atoms.jsonl` holds **637 atomic claims** (one checkable statement each) extracted from the eight
files in `docs/research/` by four Haiku readers, each with: claim, kind, source as cited in the file, the evidence text
copied from the file, `file:line`, the file's own caveat, and an `evidence_check` field.

## What this does and does not establish

- It checks that each claim is **faithful to the research files**. It does **not** check the files against the papers.
  No original paper was fetched. File 01 states every blockquote was verified against PubMed/PMC/publisher records but
  includes no verification record (atom B042). Treat every quotation and number as "as transcribed in the research docs".
- `evidence_check` compares each atom's quoted evidence with the cited file after normalising to letters and digits:

| result | atoms | meaning |
| --- | ---: | --- |
| `verbatim` | 549 | evidence text found exactly in the cited file |
| `partial` | 24 | at least half of the evidence text found |
| `unmatched_formatting_suspected` | 26 | not matched; mostly units, Greek letters, +/- and subscripts. 6 spot-checked by hand and all present in the source. The other 20 are unchecked. |
| `no_evidence_given` | 38 | the file asserts the claim with no supporting data (listed below) |

- 312 of 637 atoms have **no external citation** ("NOT CITED"). Most are the project's own measurements or methods (for example
  the 7DLI audit in files 03-04, the 44-edge A/B). That is expected for internal data, but it means those atoms cite
  no external paper. 140 distinct cited sources appear across the rest.
- 241 atoms carry a caveat the files themselves state.

## Claims asserted without evidence (38)

Grouped by what they rest on. Locators are `file:line`.

**Novelty / priority claims with no search record** (the claims most likely to be challenged):
- No GCMC, GCI, WaterMap or GIST study of the CRY1 secondary pocket exists (04:18, 07:39; D080, C155).
- Every published CRY small-molecule modulator binds the FAD pocket (04:18; D081).
- Paper 2 would be the "first thermodynamic and relational water-network map" of CRY1 pockets (README:119; A090).
- The secondary-pocket network (HOH A:602, C:693, C:721, A:650-688-676 triad, E382-N46 gate) is "previously uncharacterized" (README:100; A078).

**Mechanistic or causal statements with no data shown:**
- Ross 2017 correction "guarantees" N* ~ <N>(B_equil) (README:38; A013). Our own KL101 curve has <N>=4.84 at B_equil with N*=5 in the extrapolated range, and the AN139 re-analysis never reproduced the published N*, so this should be checked before it is relied on.
- The +12.4 kcal/mol enthalpic loss arises from altered H-bond cooperativity (01:66; B059).
- Dipole orientational order separates locked bridges from frustrated waters at equal occupancy (README:86; A069).
- Strong C-alpha restraints prevent collapse and freeze loop-wetting reorganisation (02:49; C077, C078).
- Insertion acceptance below 0.5% in congested networks (02:48; C073); GCMC cannot cross torsional barriers (02:55; C092).
- The Ross 2020 pre-hydration result explains the 0.00 kcal/mol in-window GCMC delta (07:17; C140), and `replica_exchange false` left 0.33 kcal/mol torsional and seed noise dominant (07:81; C178). Both bear directly on our A/B and are hypotheses, not shown.
- G43A/N46S and R293H collapse the secondary pocket and sever the N46-E382 gate (07:39; C158); Ser252Ala behaviour of HOH 628 (07:50; C165).
- "Late repressive CRY1 binds CLOCK:BMAL1 directly without PERs" (05:7; D144).

**Estimates and recommendations with no derivation:**
- GPU-hour estimates: Track 1 ~120-280, Track 2 ~600-1,000 (README:94, 106; A072, A083).
- Staging H-REX before GCMC is "optimal" (02:56; C096).
- Hotspot threshold DG0_bind > -2.5 kcal/mol (07:89; C181).

**Provenance gaps flagged by the extractors (not all in the 38):**
- "9 chymotrypsin-like serine proteases" but only four PDB IDs listed (01:125).
- Hsp90 S52A values listed under a heading naming two papers without saying which reports them (01:76).
- Serine loop "~20-30 A from the FAD pocket" cross-references file 04, which gives no such distance (03:17).
- F41S "complete arrhythmicity" and G106W "abolishes CLOCK binding" cite no source; the only quote (Rosensweig 2018, 04:33) reports arrhythmicity, not those strengths (04:70, 78).
- "17.6 kcal/mol (~29.5 kBT) artificial penalty" has no derivation (05:52).

## How to use `atoms.jsonl`

One JSON object per line. Useful filters: `evidence_check == "no_evidence_given"` (claims to substantiate before they go in a
manuscript), `source_cited == false` and `kind == "hypothesis"` (priority claims), `kind == "proposed_experiment"` (14
experiments, each with its stated confirm/refute outcome where the file gives one). IDs `A`-`D` index the four readers
(A: README + bibliography, B: file 01, C: files 02 + 07, D: files 03-05).
