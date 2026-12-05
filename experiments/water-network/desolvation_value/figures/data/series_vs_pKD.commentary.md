# desolvation_value: the data behind D0 to D4

Sources: /home/ben/code/projects/water-network/experiments/desolvation_value/data/scored.csv (485 complexes), /home/ben/code/projects/water-network/experiments/desolvation_value/data/quarantine.csv, /home/ben/code/projects/water-network/experiments/desolvation_value/results/claims.json, /home/ben/code/projects/water-network/experiments/desolvation_value/results/arms.csv.
Rows in 494, kept 485, left out 9 (5 pK_D disagreements between the two input tables, 4 blank MOPAC energies). Note: logs/join_and_score.txt calls all 9 'blank MOPAC energy'; the quarantine table says otherwise.

rho with pK_D, plotted from claims.json (relate), beside analyse.py's own bootstrap (arms.csv):

- D0_size_is_the_bar: +0.5326 [+0.1357, +0.6747], verdict refuted (claimed 0.0); arms.csv +0.5326 [+0.1374, +0.6757]
- D1_gas_interaction_ranks: -0.5111 [-0.6413, -0.1176], verdict refuted (claimed 0.0); arms.csv -0.5111 [-0.6415, -0.1175]
- D2_desolvation_adds_ranking: -0.4118 [-0.5920, -0.0209], verdict refuted (claimed 0.0); arms.csv -0.4118 [-0.5886, -0.0134]
- D3_desolvation_alone: +0.4237 [+0.1718, +0.5324], verdict refuted (claimed 0.0); arms.csv +0.4237 [+0.1745, +0.5330]
- D4_control_finds_nothing: -0.0291 [-0.1373, +0.0631], verdict agrees (claimed 0.0); arms.csv -0.0291 [-0.1389, +0.0629]

D0 to D3 are refuted because each claimed rho = 0 and each interval excludes 0; D4, the random control, agrees. Desolvation against heavy-atom count is rho +0.696 (logs/analyse.txt), so its signal is size.

Figure: /home/ben/code/projects/water-network/experiments/desolvation_value/figures/data/series_vs_pKD.png
Figure: /home/ben/code/projects/water-network/experiments/desolvation_value/figures/data/rho_dot.png
Figure: /home/ben/code/projects/water-network/experiments/desolvation_value/figures/data/quarantined_rows.png
