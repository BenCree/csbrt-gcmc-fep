# K4_the_exact_bound_is_the_closed_form_two_ways_KNOWN_ANSWER

KNOWN ANSWER, the same quantity two ways. The cohort answer this amendment returns is arithmetic on claimcheck's own exact interval, so the interval function has to be the one the verdicts use. `claimcheck.relate.clopper_pearson(n, n)` is compared with its closed form 0.025 ** (1 / n) over every cohort size in the sweep, computed in the rule without calling claimcheck.

spearman r = +1.000, 95% CI [+1.000, +1.000] over 200 cohort_size(s), p < 0.0005, R² = 1.000 (on ranks); claimed +1.00: AGREES. claimed 1.0 lies within the 95% CI [1.000, 1.000] for r = 1.000, resampling 200 cohort_size(s)

System gcmc_ab_targets; 200 rows, level toy; data sweep_nofn: data/recovery_cohort_nofn.csv

The canvas: x axis sweep_nofn.cp_lo (1), y axis sweep_nofn.cp_lo_closed_form (1). 200 points from data/recovery_cohort_nofn.csv; one point is one row. 200 cohort_size(s), all points one colour, because more than 20 colours cannot be read. The straight line is y = x, at 0.6 pt; both columns are in 1. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
