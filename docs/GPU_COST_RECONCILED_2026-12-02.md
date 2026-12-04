# GPU cost reconciliation, EV-A71 2A campaign (2026-12-02)

Read-only. Every GPU-hour figure here is Elapsed (sacct ElapsedRaw, seconds) times GPUs allocated (sacct AllocTRES `gres/gpu`), divided by 3600. Every task seen had `gres/gpu=1`. "Aggregate ns" is never used as hours.

## How the numbers were made

- Accounting pulled with `ssh thira "sacct -S 2026-07-01 -u moshe -X -n -P -o JobID,JobIDRaw,JobName,Submit,Start,ElapsedRaw,State,NodeList,AllocTRES,Partition"` (3,469 rows) and the same for `-u ben` (28,499 rows). Saved copies: `/tmp/claude-1018/-home-ben-code/1c080148-ea13-4cb1-87d1-0558ae0c220b/scratchpad/sacct_moshe.psv` and `.../sacct_ben.psv`. Aggregation by awk over those files; job-to-series map in `.../mosh_map.txt` and `.../armmap.txt`. sacct still holds these jobs (earliest `ben` record 2025-04-09, earliest `moshe` record 2026-07-13), so nothing here has aged out.
- Per-leg times are the line "Simulation finished. Run time: N minutes" in each leg's `log.txt` (somd2), read with grep: `/work/ben/fep_ab/runs/<arm>/rep<N>/<edge>/{bound,free}/log.txt` and `/home/moshe/cry/project_2/runs/<series>/<edge>/{bound,free}/log.txt` on thira. Each completed leg has exactly one such line. Saved: `.../ab_legs.psv`, `.../std_legs.psv`.
- GPU model per node from `ssh thira sinfo -N -h -o "%N %G"`: g = RTX 2080 Ti, h and i = RTX 3090, j = RTX 4090, k and l = RTX 4000 Ada, m0 = RTX PRO 4500 Blackwell. The run records themselves do not name a GPU; the node name in sacct is the link.
- Quartiles are nearest-rank (index (n+1)/4 and 3n/4 of the sorted values), not interpolated.

## A. Measured (sunk) costs

| # | What | Tasks | GPU-h | Source and reconciliation |
|---|---|---|---|---|
| A1 | Endpoint GCMC density series S0, 32 ligands x 6 replicas | 192 of 192 COMPLETED | **152.60** | sacct job 61761 (moshe), 1 GPU each, 2,745 s median per task [q1 2,590, q3 3,109], range 2,517 to 3,605 s. Nodes: k (RTX 4000 Ada) 89 tasks, i (RTX 3090) 69, h (RTX 3090) 34. Earlier cancelled `ev71-series` submissions add 0.09 GPU-h (18 tasks). Not 240: 240 is a receipt's nanoseconds. |
| A2a | fep-runs S1 (no REX, 5 ns/window) | 156 tasks, 153 COMPLETED | **566.85** | sacct jobs 66049, 66126, 66135. Logs: bound 385.54 + free 180.64 = 566.18 GPU-h (agrees to 0.1%). |
| A2b | rex S2 | 156 tasks, 138 COMPLETED | **402.36** | jobs 67746, 67748, 67750. Logs: bound 268.04 + free 121.81 (138 of 156 free legs have a Run time line) = 389.85; the 12.5 GPU-h gap is the 18 free legs that ran and failed. |
| A2c | rex2 S3 | 156 of 156 | **365.65** | jobs 68027, 68029, 68031. Logs: 242.01 + 121.12 = 363.13. |
| A2d | rex-lambda21 S4 (8 edges, 21 windows) | 24 of 24 | **119.38** | jobs 68230, 68232, 68234. Logs: 79.84 + 39.11 = 118.95. |
| A2e | Failed or cancelled attempts | n/a | 143.0 | 1.13 (65970, PTX error 222) + 0.16 + 0.23 + 2.44 + 139.02 (job 66290, 44 of 52 COMPLETED; that it is the `fep-runs-failed-0731` attempt is INFERRED, not checked). |
| A3 | GCMC A/B `/work/ben/fep_ab`, all arms | 360 | **912.77** | sacct name `fepab`, 1 GPU each. On arm 579.49 (22.46 six-edge + 520.24 full + 36.79 recovery); off arm 255.91 (29.37 + 211.63 + 14.91); six single-parameter arms 77.05; cancelled 0.32. Check: 579.49 + 255.91 + 77.05 + 0.32 = 912.77. |
| A4 | GCI titration pilot | 36 windows | **16.97** | Not on thira, no sacct. `/home/ben/code/projects/free-energy/experiments/ev71_gci_titration_pilot/logs/sweep.log`: Snakemake start 2026-11-28 02:49:24, finish 19:47:47, so 16 h 58 min 23 s = 16.97 h on one RTX 4000 Ada (nvidia-smi on this host), six windows sharing the card. Cross-check: 36 windows / 6 at a time = 6 batches x 10,177 s median window = 61,062 s = 16.96 h. The 101.77 h you get by adding the 36 window wall times (`GCI_WINDOW_TOTAL_WALL_SECONDS` in `logs/window_*.log`, sum 366,355.7 s) is NOT GPU-hours. |
| A5 | Edge-filter and spread-weight experiments | n/a | **0** | CPU only: `/home/ben/code/projects/free-energy/experiments/fep_edge_filter_retrospective/Snakefile` line 21 and `.../fep_spread_weighted_fit_exploratory/Snakefile` line 18 both state "CPU seconds, no GPU, no cluster". The 618 `gcmcab_pp` post-processing tasks in sacct carry no `gres/gpu` and total 0.106 h elapsed. |

Also found: no-GCMC smoke (S6) 0.06 GPU-h (ben, 4 tasks) + 0.06 (moshe, 3 tasks), plumbing only. Seeded replicates, job 123437 (ben, k2, RTX 4000 Ada): RUNNING at query time, 2 tasks at 1,372 s each so far = 0.76 GPU-h, task 2 PENDING; not counted as sunk.

### Reconciling ab_cost.csv

`/home/ben/code/projects/water-network/gcmc-miel/gcmc_ab/data/ab_cost.csv` gives 135.28 (off) and 461.46 (on) GPU-h. Both are bound-leg only, summed from `data/costs.csv`, which is a 2026-09-11 09:32 snapshot: 123 complete off legs and 144 complete on legs (`awk` over `costs.csv`: 487,026 s and 1,661,255 s). Today all 153 legs of each arm are complete (`ls .../bound/fep_leg.complete.json`: 51 per replicate, both arms). From the somd2 logs now: off bound 172.95, on bound 492.42 GPU-h. So 135.28 is 78% of the off bound leg (135.28 / 172.95) and 53% of the off tasks (135.28 / 255.91), and the two totals in ab_cost.csv sum over different leg counts (123 against 144). They are not the campaign cost. The "3.187x" multiplier is bound-leg only; whole-task (bound + free + preparation) from sacct is 13,412 s / 5,618 s = 2.39x, and that is the one that applies to a budget.

## Per-leg and per-task measured quantities used for projection

fep_ab protocol: 2.5 ns/window, 4 fs, 11 windows, 153 completed tasks per arm. S1 (`fep-runs`) bound `config.yaml` for edge x6738a_to_x7024a differs from fep_ab gcmc_off only in `runtime` (5000 ps against 2500 ps), output directory and overwrite (`diff <(sort a) <(sort b)`).

| Per edge-replicate, hours | median | q1 | q3 | n |
|---|---|---|---|---|
| bound leg, GCMC off, 2.5 ns | 1.041 | 0.984 | 1.498 | 153 |
| bound leg, GCMC on, 2.5 ns | 3.159 | 3.066 | 3.484 | 153 |
| free leg, 2.5 ns (off arm) | 0.532 | 0.442 | 0.592 | 153 |
| free leg, 5 ns (S1) | 1.163 | 0.995 | 1.394 | 156 |
| bound leg, GCMC off, 5 ns (S1) | 2.095 | 1.967 | 3.004 | 156 |
| task, GCMC off, 2.5 ns (**A**) | 1.561 | 1.412 | 2.086 | 153 |
| task, GCMC on, 2.5 ns (**B**) | 3.726 | 3.538 | 4.167 | 153 |
| task, GCMC off, 5 ns (S1 measured, **C**) | 3.286 | 2.954 | 4.390 | 153 |
| task, GCMC on, 5 ns (**D** = 2 x B, ASSUMED) | 7.451 | 7.077 | 8.334 | n/a |

Tasks include preparation (about 0.012 h each: (255.92 - 254.07) / 153 for the off arm). The spread is mostly GPU model, see below.

### Speed by GPU model (median task seconds, sacct completed tasks)

| Node (GPU) | fep_ab off | fep_ab on | S3 rex2 | S1 fep-runs | S0 density |
|---|---|---|---|---|---|
| j (RTX 4090) | 4,218 (n=24) | 9,855 (n=12) | 6,178 (n=50) | none | none |
| i (RTX 3090) | 5,502 (49) | 12,954 (40) | 8,848 (15) | 10,437 (38) | 2,579 (69) |
| h (RTX 3090) | 5,659 (38) | 12,997 (42) | 8,682 (28) | 10,891 (43) | 2,702 (34) |
| k (RTX 4000 Ada) | 8,094 (42) | 15,332 (59) | 10,581 (36) | 15,834 (72) | 3,111 (89) |
| g (RTX 2080 Ti) | none | none | 9,889 (27) | none | none |

Relative to a 3090 (i): 4090 is 1.30x faster off (5,502 / 4,218), 1.31x on (12,954 / 9,855), 1.43x on S3 (8,848 / 6,178); RTX 4000 Ada is 0.68x off (5,502 / 8,094), 0.84x on (12,954 / 15,332); 2080 Ti 0.89x on S3 (8,848 / 9,889). Same-node 5 ns against 2.5 ns, GCMC off: h 10,891 / 5,659 = 1.92, i 10,437 / 5,502 = 1.90, k 15,834 / 8,094 = 1.96. That is a measured check of linearity in window length for GCMC off only (slightly sub-linear, fixed preparation and 100 ps equilibration per window); it is confounded by different edges and no seed control. For GCMC on at 5 ns there is no measurement.

## B. Projections (edge-replicates x per-task median, range from per-task q1 and q3)

Assumptions: cost is linear in window length (2.5 to 5 ns) for GCMC on, UNTESTED; EV-A71 2A per-edge cost applies to other proteins, UNTESTED; "5 outlier edges" is not defined in any file I found (`grep -i outlier` hit only `replicate_average_report.md` and `AN139_KL101_FEP_REPORT.md`), so an average edge is used. Totals use medians as requested; per-task means are higher (off 1.673 h, on 3.787 h, S1 3.620 h), so mean-based totals are 2 to 10% higher. Quartile sums are a crude range, not an interval.

| Item | Edge-reps | 2.5 ns, GPU-h [q1, q3] | 5 ns, GPU-h [q1, q3] |
|---|---|---|---|
| (i) 5 outlier edges x 3, GCMC off | 15 | 15 x 1.561 = 23.4 [21.2, 31.3] | 15 x 3.286 = 49.3 [44.3, 65.9] |
| (i) same, GCMC on in bound leg | 15 | 15 x 3.726 = 55.9 [53.1, 62.5] | 15 x 7.451 = 111.8 [106.2, 125.0] |
| (i) both | 30 | 79.3 [74.3, 93.8] | 161.1 [150.5, 190.9] |
| (ii) full no-GCMC unseeded control | 153 | 153 x 1.561 = 238.8 [216.0, 319.2] | 153 x 3.286 = 502.8 [452.0, 671.7] |
| (iii) full seeded-replicate repeat (GCMC off, 5 ns per `/work/ben/ev71_seeded_replicates/configs/somd2_config.yaml`) | 153 | n/a | 153 x 3.286 = 502.8 [452.0, 671.7] |
| (iv) full paired GCMC-on repeat | 153 | 153 x 3.726 = 570.1 [541.3, 637.6] | 153 x 7.451 = 1,140 [1,083, 1,275] |
| (v) OpenFE water set, SOMD2 GCMC off, 1 replicate | 89 | 89 x 1.561 = 138.9 [125.7, 185.7] | 89 x 3.286 = 292.5 [262.9, 390.7] |
| (v) same, 3 replicates | 267 | 416.7 [377.1, 557.0] | 877.4 [788.7, 1,172.1] |

(v) edge count is from the repository: `grep -c '<edge '` on each `ligand_network.graphml` under `/home/ben/code/shared/data/benchmarks/IndustryBenchmarks2024/industry_benchmarks/input_structures/prepared_structures/water_set/`: brd4 8, chk1 15, hsp90_kung 13, hsp90_woodhead 4, scyt_dehyd 7, taf12 8, thrombin 30, urokinase 4 = 89 edges; ligands by `grep -c '^$$$$'` on `ligands.sdf` = 8 + 13 + 11 + 4 + 7 + 8 + 21 + 4 = 76, matching the 76 stated.

(ii) overlaps what exists: the `gcmc_off` arm is already 153 completed tasks at 2.5 ns (255.92 GPU-h sunk). It differs from "unseeded" only if that means a different start frame; no run in `fep_ab` or S1 to S4 set a velocity seed (somd2 2026.1.0 has none; METHODS_GATHERED line "Seeds: none set for SOMD2").

Totals, items (i) both + (ii) + (iii) + (iv) + (v):

- Low design (2.5 ns everywhere except (iii) which is fixed at 5 ns; (v) one replicate): 79.3 + 238.8 + 502.8 + 570.1 + 138.9 = **1,530 GPU-h**, range 1,409 to 1,908.
- High design (5 ns everywhere; (v) three replicates): 161.1 + 502.8 + 502.8 + 1,140 + 877.4 = **3,184 GPU-h**, range 2,926 to 3,982.

## Three biggest caveats

1. ab_cost.csv is stale and mixes counts (123 off legs, 144 on legs, snapshot of 2026-09-11) and its 3.19x is bound-only; the budget multiplier is 2.39x per task. Any earlier cost quoted from 135.28 or 461.46 understates the campaign (A3 is 912.77).
2. Projections use one GPU mix: tasks ran on k, i, h, j nodes and the q1 to q3 spread is mostly the node (RTX 4090 1.3x, RTX 4000 Ada 0.68x of a 3090). A job landing on k nodes only costs more GPU-h than one on j. Wall-clock is not given.
3. The 5 ns GCMC-on figures (D, items (i), (iv) at 5 ns) and all of (v) rest on untested assumptions (linearity in window length with GCMC on; EV-A71 cost transferring to other proteins). GCMC off at 5 ns is measured (S1) and the GCMC-off same-node scaling is 1.90 to 1.96, not exactly 2.

Missing records: GPU model is not in any run record (only node name via sacct plus `sinfo`); which array was which replicate in S1 to S4 is not recorded; attribution of job 66290 is inferred; the GCI pilot has no sacct record (run off the cluster); the 5 outlier edges are not defined in a file.
