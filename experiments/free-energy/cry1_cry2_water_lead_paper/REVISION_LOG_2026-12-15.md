# Manuscript Revision Log (2026-12-15)

Source review file: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/corrections.docx`
Target manuscript: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_water_lead_paper`

## Section 1: Front Matter, Graphical Abstract (Figure 1), and Abstract

### Plan and Scientific Sense-Check
1. Remove the internal Claimcheck audit subtitle from the manuscript front matter so the paper opens directly as an external research article with superscript numbered citations and two-decimal-place precision.
2. Replace Figure 1 with a five-step prospective graphical abstract (`1. Pocket Preparation`, `2. SPO-GCMC Sampling`, `3. Network Stability (GCI)`, `4. Polarizable Scoring`, `5. Lead Selection`) containing zero benchmark numbers and zero internal SHA digests.
3. Replace "protein shells block water exchange" with the physically specific mechanism: "protein side chains can prevent water exchange during standard nanosecond molecular dynamics."
4. State explicitly that the open-source workflow evaluates both labile and non-labile pocket water placement and ligand binding, tested retrospectively on relative binding free-energy benchmarks and prospectively on mammalian circadian receptor isoforms CRY1 and CRY2.
5. Sense-check on "proteins (isomers?)": CRY1 and CRY2 are paralogous protein isoforms, not chemical isomers. Use "isoforms" throughout the manuscript.
6. Report the Hsp90 structural dewetting error reduction as `-0.96 ± 0.68 kcal/mol` without 95% confidence-interval brackets or internal verdict labels, omit "replica exchange" jargon from the Abstract, introduce the Spatial-Polar Orientational (`SPO`) GCMC sampler and coupled active-boundary titrations, and state that compact CRY1 and CRY2 leads were selected for experimental assay.

### Drafted Section Text (Abstract)
Buried water molecules govern ligand affinity and receptor selectivity, yet protein side chains can prevent water exchange during standard nanosecond molecular dynamics. Here we evaluate labile and non-labile pocket water placement and ligand binding using an open-source grand-canonical workflow. We test this workflow retrospectively on relative binding free-energy benchmarks and prospectively on mammalian circadian receptor isoforms CRY1 and CRY2.

In retrospective OpenFE perturbations on Hsp90, pre-perturbation grand-canonical water seeding lowers structural dewetting error by -0.96 ± 0.68 kcal/mol. Without active water insertion during perturbation windows, however, buried pocket water counts remain locked to their starting states. To sample ligand-occupied pockets directly, our Spatial-Polar Orientational (SPO) grand-canonical sampler raises coupled GPU water acceptance 26.8-fold on holo CRY2 without shifting equilibrium hydration. Coupled chemical-potential titrations inside active-boundary spheres then reveal divergent labile-water stability between CRY1 and CRY2 despite shared histidine anchor waters. Two polarizable neural potentials agree on cooperative three-body water bridging within each isoform, guiding volume-bounded selection of compact CRY1 and CRY2 leads for experimental assay.
