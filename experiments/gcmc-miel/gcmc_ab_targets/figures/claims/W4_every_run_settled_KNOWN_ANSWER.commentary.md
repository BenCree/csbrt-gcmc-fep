# W4_every_run_settled_KNOWN_ANSWER

A run that hit its cap is a run whose water number was still moving, and its sites are not an equilibrium network. gcmc_md_water left 9 of 15 pockets still filling after 1 ns, which is why the settle test exists. If this is refuted the cost in W1 is a lower bound and the production length has to go up before the A/B uses any of these waters.

fraction = 1, 95% CI [1, 1] over 3 run(s); claimed range [0.99, 1]: AGREES. the 95% CI [1, 1] for fraction = 1, resampling 3 run(s) lies within the claimed range [0.99, 1]

System gcmc_ab_targets; 3 rows, level reference; data cost: data/gcmc_cost.csv

The canvas: x axis cost.settled (1), y axis cost.settled (1). 3 points from data/gcmc_cost.csv; one point is one row. 3 run(s), one colour per run, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
