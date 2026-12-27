# RANDOM_GAUSSIAN_NULL_CONTROL

RANDOM CONTROL: deterministic standard-normal noise (random.Random(20261229).gauss(0, 1)) over 12 tasks stays centered near zero inside [-0.75, 0.75].

mean = -0.09511, 95% CI [-0.6002, 0.3969] over 12 task_id(s); claimed range [-0.75, 0.75]: AGREES. the 95% CI [-0.6002, 0.3969] for mean = -0.09511, resampling 12 task_id(s) lies within the claimed range [-0.75, 0.75]

System cry1_cry2_prospective_panel_27p5ns_md; 12 rows, level reference; data probes_cry1_12: data/probes_cry1_12.csv

The canvas: x axis probes_cry1_12.random_gaussian (1), y axis probes_cry1_12.random_gaussian (1). 12 points from data/probes_cry1_12.csv; one point is one row. 12 task_id(s), one colour per task_id, each named in the key (matplotlib tab20). The value is spread over the task_id on the x axis, which is the axis the interval is taken over, not a second measured quantity. The horizontal lines, each at 0.6 pt, are claimed lower bound at -0.75; claimed upper bound at 0.75; estimate at -0.095111. No error bars are drawn: the interval in the result line above belongs to the claim, not to a point.
