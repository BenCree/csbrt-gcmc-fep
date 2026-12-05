# Replicate against replicate on the EV-A71 2A pyrrolidine FEP network

## Caption

A71EV2A (EV-A71 2A protease), 51 edges over 32 congeneric pyrrolidine compounds, three replicates of one SOMD2 2026.1.0 relative-FEP protocol. One point is one edge: its relative binding free energy in replicate 1 on the horizontal axis against the same edge in replicate 2 (blue circles) or replicate 3 (red squares) on the vertical. The grey line is y = x, where every point would lie if the calculation reproduced exactly. No error bars are drawn: the within-run MBAR uncertainty is 0.07 kcal/mol at the median and would be smaller than the markers, which is the point the figure makes against it. ΔΔG is oriented G(state_b) - G(state_a), so a negative value means state_b binds more tightly.

## What it shows

The three replicates start from identical bound coordinates: the same sha256 for every edge, read from each edge's own preparation record. They differ only in the unseeded Langevin stream. So every departure from the grey line is sampling noise at one fixed starting structure, and the median departure is 0.33 kcal/mol while 5 edges depart by more than 2 kcal/mol. The experimental affinities of all 32 compounds span 3.97 kcal/mol, so the points far from the line are predicting single-substituent changes larger than the whole measured range of the series.

The figure also shows what the design cannot do. Because the starting coordinates are held fixed, nothing here varies the GCMC water placement, and no part of this scatter is evidence about GCMC either way.

## Data

/home/ben/code/projects/free-energy/experiments/gcmc_fep_scatter/data/edges.csv, one row per edge, written by the `tables` rule of that experiment's Snakefile from records staged out of thira:/home/moshe/cry/project_2/runs.
