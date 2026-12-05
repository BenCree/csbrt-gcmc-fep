# recovery_cohort.png

**Caption.** What cohort a per-target crystal-water recovery claim needs, computed with
claimcheck's own exact interval (`claimcheck.relate.clopper_pearson`, the function
`binomial_count` adjudicates with). One line is one assumed true per-water recovery rate; the y
value is the lower bound of the exact two-sided 95% interval at that rate and that cohort size,
which is the quantity a `claimed_range` is read against. The dashed grey line at 0.5 is the lower
bound of the range every per-target recovery claim of this campaign was registered with
(claimed_range [0.5, 1.0]); a claim agrees only where its line is above it. The dotted red line at
0.839 is the highest measured count-matched random rate over the three targets, the bar an
arm has to clear to be distinguishable from random placement. The pale vertical lines are the
cohorts the campaign actually had: 1, 2, 3 deposited waters per target. No error bars: every
value is exact arithmetic on the binomial interval, not an estimate.

**What it shows.** A perfect placer needs 6 deposited waters before the exact interval
clears 0.5, 9 at a true rate of 0.9, 12 at 0.8 and 25 at 0.7; at a true rate of 0.5 or below no
cohort of any size can put the whole interval above 0.5. Against the random bar instead of the
0.5 bar, a perfect placer needs 21 waters, and nothing below a true rate of 0.9 clears it at any cohort size in the sweep (up to 200 waters). At the one to three waters these targets hold, no line is above either bar,
so the campaign's recovery claims could be refuted and could never be confirmed. The number nine that `gcmc_water_retention`'s C1
carries as the design requirement is the bound of a ONE-sided 95% interval (0.05 ** (1/9) =
0.717); claimcheck's interval is two-sided, where the figure to quote is 0.025 ** (1/n) and the
smallest cohort that clears 0.5 at n of n is 6.

**The scalar is not a claim.** The minimum cohort size is a deterministic design calculation with
nothing resampled, and claimcheck has no estimator for "the smallest n at which an interval clears
a bar". It is registered in context.pending.toml and the whole (cohort size, rate, bound) table is
the deliverable, because which assumed rate and which occupancy floor to plan on are the project
owner's decisions.

**Data.** /home/ben/code/projects/water-network/gcmc-miel/gcmc_ab_targets/data/recovery_cohort.csv
and data/recovery_cohort_minimum.csv, written by the `recovery_cohort` rule of that directory's
Snakefile.
