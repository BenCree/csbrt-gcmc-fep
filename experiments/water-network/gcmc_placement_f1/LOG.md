# gcmc_placement_f1 lab book

## 2026-10-21, registration (before any F1 was computed)

Lab-book entry, as written in the session reply before the first file of this directory existed.

1. **Question.** Does GCMC water placement classify deposited crystal waters correctly, counted as true positives, false positives and false negatives and summarised as F1 per receptor, and does it beat the random control and the polar-contact standard? F1 above both in more than half the receptors means placement carries information beyond contacts; F1 at or below them means the recall-only result overstated it. Owner instruction 2026-10-21: Spearman cannot count placed, missed and invented waters; use F1.
2. **Data.** `/home/ben/code/projects/water-network/gcmc-miel/water_placement/data/viewer.json` (per receptor: sites at occupancy 0.2 or above, deposited waters, ligand heavy atoms, polar-standard points, stored recall row) and `.../water_placement/data/raw/prepared/<code>/receptor_whole.pdb` for the random control. Free run 15 receptors (14 with deposited waters), frozen run 8 (7 with). Independent unit: the receptor.
3. **Method.** One-to-one matching (Hungarian on distance, pairs within 1.4 A). TP matched pair, FP unmatched point, FN unmatched deposited water, F1 = 2TP / (2TP + FP + FN). Predicted points: GCMC sites at occupancy 0.5 or above, the polar standard, 200 seeded random draws regenerated with seed 20261021. The 1.4 A and 0.5 cut-offs are inherited unchanged. **Choices that could have gone differently:** (a) one-to-one against the registered any-within recall, which lets a site cover several waters; (b) the ligand-volume asymmetry registered in water_placement (apo GCMC fills the ligand volume, the holo crystal cannot hold a water there): the primary arm keeps those points, the secondary arm drops points within 2.6 A of a ligand heavy atom for all three methods alike.
4. **Controls.** Random: 200 draws in the water-accessible volume. Standard: polar-contact points. Known answers: the deposited waters used as predictions give F1 = 1 (K1); one-to-one recall is at most any-within recall (K2); regenerated random any-within recall falls inside the stored 95 per cent band (K3). Dimension-matched Gaussian (R1). Degenerate: a constant column returns unverifiable (U1).
5. **Units.** Counts of waters and points; F1 dimensionless; one number is one receptor's F1 for one arm. Headlines are sign tests over receptors, ties counting as neither; the one mean (P3) carries its receptor bootstrap interval. No true negatives exist for placement in continuous space, so no accuracy and no MCC.
6. **Cost.** CPU seconds, local, deterministic. No GPU, no thira.

Predictions P1 to P4 and the controls K1 to K3, R1, U1 are in `context.toml`, each for the free and the frozen run.

**Registration receipt.** `context.toml` sha256 `cf65acb3f86fb91c61e8653641abeae87ca03ba7bac315bd9d47adb8fe6a3b01` (18 claims), computed before `scripts/compute_f1.py`, the tests or any data file existed.

**What I had seen before registering.** The stored recall results in `water_placement/data/viewer.json` (free: recall above random in 10 of 14, p = 0.18; at least the standard's in 7 of 9 non-ties; frozen 6 of 7 and 4 of 4), and recall 0.375 and 0.75 for the first two free receptors from `data/recall.csv`. No precision, TP, FP or F1 had been computed. This is why P1 and P2 are the weak claim (more than half) and P3 a one-sided bound.

**Checks before writing code.** `check_bestpractices.py --severity must` run at the start; its output was the known baseline list and I did not compare it against `ledger/baseline.json` line by line. Host: 251 GB RAM, 14 GB free, load 1.0, no GPU use, nothing of this project running.

## 2026-10-21, stage 1 result and amendment 1 (burial and occupancy sweep), registered before they were computed

**Stage 1 ran** (`snakemake -c2`, seconds, CPU): free 14 receptors scored, frozen 7; 3G0W excluded in both runs (no deposited waters in the sphere, `data/f1_excluded.csv`). 18 claims: 12 agree, 6 unverifiable, 0 refuted (`results/claims.json`). The three known answers (K1 F1 = 1 on the deposited waters, K2 one-to-one recall at most any-within recall, K3 regenerated random control inside the stored band) agree on both runs. Headline, per `results/claims.json`: GCMC beats the random control's F1 in 11 of 14 free receptors (0.786 [0.571, 1.0], P1 agrees) and 6 of 7 frozen; mean GCMC F1 is 0.244 [0.155, 0.331] free and 0.223 [0.129, 0.313] frozen (P3 agrees: below 0.5), because precision is low (many predicted sites have no deposited water within 1.4 A). Against the polar standard it is unresolved on the free run (7 of 9 non-ties, P2 unverifiable). R1 (Gaussian control) is unverifiable at 14 and 7 receptors: the interval is too wide to say a random column ranks nothing.

**Amendment 1** appended to `context.toml`: 12 more claims (B1, B2, K4, R2, S1, U2, each for free and frozen), registered after stage 1 and before any burial or sweep number existed. Stage-1 claims untouched. `context.toml` sha256 after the amendment `a091848e5010527765dbc2a74fc7e34a16cd2caaf8613ea995e5f7b0c0c575c8` (30 claims); the stage-1 file is kept at `data/context.stage1.toml.bak`.

Seen before registering: the stage-1 F1 table, so **S1 is not blind**. B1 and B2 were written before any burial was computed. Burial is receptor heavy atoms within 4.5 A of the water oxygen (gcmc_md_water's definition); 5.0 A (ev71_water_network's, there pocket plus ligand atoms) is carried as a sensitivity column.
