# Paper verification of the `docs/research/` claims

Generated 2026-12-04. The earlier `EVIDENCE_REPORT.md` checked each atom against the research files.
This step goes one level deeper: it fetches the **original papers** and checks whether the file's
quotes and numbers are actually what the paper says.

## Method and its limits

- Scope: the **248 atoms** that are a quote or a measurement **and** cite an external paper. The other
  389 atoms (the project's own measurements, methods, hypotheses) have no external paper to check.
- Six Haiku readers resolved each paper (DOI → Europe PMC open-access full text where possible, else
  PMC / publisher / RCSB) and recorded a verdict, the URL, and a copied passage.
- **These verdicts are machine reads, not a human literature check.** Two known weaknesses: paywalled
  publishers (ACS, Nature, Cell, Springer) returned 403 for many papers, so a large block is
  `unverifiable` (abstract only); and one verdict (B121) is internally inconsistent and is marked
  `disputed`. Treat `contradicted` from full text as "very likely a real error, confirm by eye";
  treat everything `abstract_only` as "not yet checked".

## Results

| verdict | atoms | meaning |
| --- | ---: | --- |
| supported | 122 | the paper states it (value + system, or wording, match) |
| unverifiable | 74 | only the abstract or nothing was reachable; claim not in what was read |
| not_found | 24 | the full text was read and the claim is not in it |
| contradicted | 20 | the paper gives a different value, wording or meaning |
| wrong_citation | 7 | the DOI/PMID/title resolves to a different paper than cited |
| disputed | 1 | the two reads of this atom disagree (B121) |

Access: 123 atoms read from full text, 95 abstract-only, 30 no access.

## Contradictions read from full text (confirm these by eye, then fix the source file)

These are the ones worth acting on first; each cites the passage the reader copied.

**Numbers that do not match the paper**
- **B112** (`01:125`): claims GIST ΔG vs subpocket hydrophobicity **R = 0.88**; paper (Kraml et al., PMC7032847) says **0.70** for the subpocket (0.88 is a different, all-protease correlation).
- **B071** (`01:76`): Hsp90α S52A **−TΔS = +4.16**; paper Table 2 (PMC6718336) column reads **−4.16 ± 0.19**. A sign error in the paper's own ΔG/ΔH balance is possible, so this one genuinely needs a human to read Table 2.
- **A151** (`06:76`): Miller 2021 PDB IDs listed as **7D19, 7D1C**; the full text (PMC8255803) lists **7D0M, 7D0N, 7EJ9, 7DLI** — the two IDs cited are not in it.
- **D116** (`04:73`): a Val38 atom at **(−9.191, 1.227, −26.316)** in PDB **6OF7**; the downloaded 6OF7 has no Val38 in chain A and no atom at that coordinate. Looks fabricated.

**Mechanism or attribution mis-stated**
- **C105 / C106** (`02:74`): GrandFEP RMSE **0.92 / 0.95 kcal/mol** attributed to "GCMC + REST2 + TFMC" and "water-swap MC + REST2 + TFMC"; the paper (PMC13374029) gives 0.92 for **GCMC alone** and 0.95 for **water-swap MC alone**, no REST2/TFMC in that benchmark.
- **C077** (`02:49`): "strong **Cα** restraints (100 kJ/mol/nm²)"; Ge et al. 2022 (PMC9241631) applied **10 kcal/mol/Å² on all protein heavy atoms** — a different restraint, ~40× stronger and not Cα-only.
- **C062** (`02:40`): "NCMC water hopping … **less efficient than grand**"; the paper calls NCMC hopping **efficient** (only BLUES is called less efficient).
- **C148 / D088** (`07:25`, `04:26`): CLOCK W362A / CRY1 R109Q / P39A "**abolish the repressive complex**" / "disrupt **ternary CRY1:CLOCK:BMAL1**"; Michael 2017 (PMC5321004) reports disruption of the **binary CRY1:CLOCK PAS-B** complex.
- **C152** (`07:29`): Gül 2020 relay given as "**R293–D389–serine loop**"; paper (PMC7863883) names the pathway **His293–Ile392–Ser391–Trp390–Gly43** (no Asp389).
- **C153** (`07:30`): Xing 2013 FBXL3 W428 contacts given as **Gln289 / Ser396 / Arg358** with Kd <50–100 nM; paper (PMC3618506) reports mCRY2 **Ser414 and Arg376** and no such Kd.
- **D146** (`05:11`): "FBXL3 **P426 stacks on W292**"; paper says Pro426 stacks against **Trp310 of mCRY2**.
- **D152** (`05:14`): BMAL1 TAD / CRY1 Kd "~1.0 µM **by NMR CSP/PRE**"; Xu 2015 (PMC4456216) measured Kd by **FP/ITC**; NMR was used to map sites, and the ~1.0 µM value was not found.
- **C151 / D153** (`07:28`, `05:15`): **4.81 ± 0.95 µM** described as the tail binding "the **secondary pocket in trans**" / "**CLOCK:BMAL1** in trans"; the paper (PMC7668087) measures the **CRY1 tail binding its own CRY1 PHR**.
- **D100** (`04:49`): N46–E382 H-bond called "**transient**"; Fribourgh 2020 (PMC7064333) says it is seen "**with high frequency**" — the opposite.
- **B066** (`01:76`): the Hsp90α 4-water cluster said to be formed by **Leu48, Asn51, Ser52, Asp93, Gly97**; paper describes a 4-water sub-pocket with **Ser52 and Ile91** (the others are pocket lining, not cluster waters).
- **C142** (`07:19`): Stachowski 2022 said to "**show** 100 K masks 298 K water states"; paper wording is "**suggest** noise in cryo datasets masks … differences", and gives no 298 K value.

**Disputed**
- **B121** (`01:134`): IRAK4 inhibitor IC50. One read confirms **187.5 nM vs IRAK4** (matches the claim); another says the designed inhibitor is **157.5 nM** and 187.5 nM is a reference compound. One human check settles it.

## Wrong citations (the DOI/PMID/title points at a different paper)

- **A153** (`06:78`): "Gül 2022, structure-based design… (M47)" — the DOI resolves to **"Discovery of a small molecule that selectively destabilizes Cryptochrome 1…"** (Gul et al., Nat Commun 2022). Different paper.
- **A154 / D143** (`06:79`, `05:7`): "Michael 2023, Nucleosome engagement by CLOCK:BMAL1 (8OSJ)" — DOI `10.1038/s41586-023-06282-3` resolves to **"Cooperation between bHLH transcription factors and histones for DNA access"**. The 8OSJ structure and the ~750 kDa claim need re-citing.
- **A103** (`06:18`): Bruce Macdonald et al. title given as "Ligand-Sensitive Water Networks…"; the DOI's title is **"Ligand Binding Free Energies with Adaptive Water Networks: Two-Dimensional Grand Canonical Alchemical Perturbations"** (same authors).
- **A113** (`06:33`): Denisov & Halle 1995 — the cited **PMID 7542475** is the Biochemistry companion; the J Mol Biol paper is **PMID 7531248**.
- **A140, A145** (abstract-only): minor PMID mismatches where DOI and title otherwise match; low priority.

Also, three bibliography entries have a PMID that is off by a few digits while DOI and title match
(Ross 2020, Miller 2020, Gül 2020) — recorded in the verifier notes, cosmetic.

## Not found in the full text (claim absent where the paper was fully read)

24 atoms. The ones that touch our own narrative: **C146** (IRAK4 12.7× selectivity), **C147** (the
HOH 628–689–699 water wire in 7DLI), **C034 / C038 / C084** (Ross/Melling cost multiples and the
CRY1 "inversion" content — the cited Ross 2017 DOI may be the wrong Ross paper; 2020 is likely
intended). See `atoms.jsonl` (`paper_check.verdict == "not_found"`).

## Bottom line

Of 248 externally-cited quote/number atoms: **122 check out**, **20 are contradicted by the paper's
own text** (14 of them substantive mechanism/number errors read from full text), **7 cite the wrong
paper**, **24 are not in the paper**, and **75 could not be reached** behind paywalls. The contradicted
and wrong-citation items above should be corrected in the `docs/research/` files before any of this
material goes into a manuscript or a grant. Every verdict, with its URL and the quoted passage, is in
`atoms.jsonl` under `paper_check`.
