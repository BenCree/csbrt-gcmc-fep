# gcmc_water_retention

**Start from the deposited waters and ask whether the method keeps them, with each water weighted
by its occupancy and given a tolerance from its own B-factor.** Project owner, 2026-11-13: "we want
to start from xstal water and in reality its probability and arbitrarily assigned electron density
can use that plus beta factors".

Directory: `/home/ben/code/projects/water-network/gcmc-miel/gcmc_water_retention`.

## Why a new experiment and not another stage of gcmc_ab_targets

The question changed, not the threshold. `gcmc_ab_targets` asked whether GCMC places waters it was
never shown, hit or miss, against a flat 1.5 A, on the 2 or 3 waters PLBenchmark's FEP input
retains. This starts the simulation from the deposited waters and measures retention: different
inputs (the deposited RCSB entries), a different protocol (seeded), a different measurement, and a
different control (seeds with no density under them). A hit-or-miss recovery metric asks the wrong
question twice, treating a probability as a point and treating an unmodelled water as an absent
one.

## Stage 1, which is what has run

The input characterisation, and the three things that can be wrong without anything raising: that
the entry and the simulation receptor are in one frame, that each water's own neighbourhood did not
move between them, and that the benchmark has enough site water, and enough partially occupied site
water, for the design to be run at all.

| claim | what it decides |
|---|---|
| `F1_<target>` (refuted, replaced) | the frame, by nearest-neighbour C-alpha. The wrong statistic where the two files hold different residues |
| `F2_<target>` | the frame, by identity-matched atoms. 95.6 to 97.0 per cent agree within 0.5 A |
| `F3_<target>` (refuted, replaced) | the per-water neighbourhood over every water of the entry, which is mostly surface |
| `F4_<target>` | the same over the waters inside the sphere: all 13 pass |
| `L1_<target>` | were these waters modelled against the ligand, which decides whether stage 2 can be apo. 12 of 13 are |
| `C1` | has a target enough site water to carry a per-target claim. 4.47 [3.07, 5.93] against the 9 needed |
| `C2` | has this benchmark any partially occupied site water. None: all 67 are at occupancy 1.00 |

## Running it

    snakemake -n all
    snakemake -c4 all        # fetch, tables, sweep, figure, verdicts, graph. CPU, seconds.

## Status

**2026-11-13: stage 1 is published and stage 2 is blocked on three decisions, not on work.** 17
claims in `results/claims.json`: 9 agree, 7 refuted, 1 unverifiable. The deposited entries hold 5,
3 and 5 waters inside the 8 A sites of p38, tyk2 and thrombin, all at occupancy 1.00, with
B-factors of 31 to 53 A^2 giving tolerances of 0.63 to 0.82 A, and 12 of the 13 are in contact with
the entry's own ligand. Over all 15 PLBenchmark targets the median site holds 4 waters and only two
reach 9. No simulation has been run and nothing has been submitted to the cluster. The decisions,
the full account and the retention ceiling that bounds what stage 2 may claim are in `LOG.md`.
