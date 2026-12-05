# W1_gcmc_costs_at_most_four_gpu_hours_a_receptor

What the A/B costs per arm per target starts here. gcmc_md_water measured 0.2 to 11.7 hours per 500 equilibration cycles over 15 PLA15 pockets, a 60-fold spread driven by system size, so a bench receptor must be measured rather than interpolated. Four hours is the number above which the GCMC arm stops being cheap next to the 4.05 GPU-hours a short MD ensemble costs per ligand, and a refutation would mean the GCMC arm has to be run on fewer targets or shorter.

mean = 0.9314, 95% CI [0.565, 1.304] over 3 run(s); claimed range [0, 4]: AGREES. the 95% CI [0.565, 1.304] for mean = 0.9314, resampling 3 run(s) lies within the claimed range [0, 4]

System gcmc_ab_targets; 3 rows, level reference; data cost: data/gcmc_cost.csv

The canvas: x axis cost.gpu_hours (h), y axis cost.gpu_hours (h). 3 points from data/gcmc_cost.csv; one point is one row. 3 run(s), one colour per run, each named in the key (matplotlib tab20). No reference line is drawn. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
