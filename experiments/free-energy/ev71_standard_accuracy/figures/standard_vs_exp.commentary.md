# standard_vs_exp

Parity scatter of predicted binding free energy against experimental binding free energy across the 32 EV-A71 2A pyrrolidines.

System: OpenBind EV-A71 2A pyrrolidine benchmark (32 ligands, 51 edges, 3 replicates). Each point is one ligand.

Filled dark circles show the inverse-variance pooled fep-runs WLS network solve, mean-centred to experimental dG (kcal/mol). Grey triangles show Rowan Scientific's released docking_am1bcc_0local shifted predictions (kcal/mol). The solid black line is y = x (0.6 pt). No error bars, titles, grids, or annotations are drawn on the canvas; adjudicated estimates, 95% bootstrap intervals, p values, and R squared values live in results/claims.json.
