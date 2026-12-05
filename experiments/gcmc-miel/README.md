# gcmc-miel

Does a GCMC-equilibrated water network carry information about ligand binding
that a dry interaction energy (miel, MACE-OFF23) does not? The projects here
test that on the miel PLA15 benchmark (15 receptors, CCSD(T)/CBS reference) and
on A71EV2A (490 compounds with pK_D over 175 Butina clusters), and check that the
GCMC runs behind the networks are sound.

Copied on 2026-09-26 from `al_mace/datasets/claimcheck/`, where every one of
these projects was ignored by git and existed on one disk only. The originals
are left in place so their absolute paths still resolve; this repository is now
the record. al_mace is retired.

## Projects

| project | question | state |
|---|---|---|
| `miel_water_ab` | does the network change what miel predicts, and are the runs sound | adjudicated 2026-09-23: A4 agrees, the network does not beat dry (rho -0.251 [-0.417, -0.032] against -0.253 dry, 175 clusters); nothing beats heavy-atom count (+0.535); G1, G2 unverifiable (occupancy ladder never tabulated) |
| `ab_effect_size` | how big was the water intervention per compound, and what does it track | adjudicated: the change does not predict affinity; it tracks neither waters placed nor ligand size |
| `pla15_gcmc_rescore` | GCMC waters on PLA15 against CCSD(T)/CBS | adjudicated: MACE dry r 0.843, with GCMC waters 0.786, with crystal waters 0.832; random control unverifiable |
| `gcmc_water_rescore` | do GCMC water sites reproduce the deposited waters' interaction energy | declared, never built |
| `pla15_water_sites`, `water_site_geometry`, `gcmc_docking_waters`, `gcmc_sampler_acceptance`, `gcmc_conformation`, `gcmc_ab` | the GCMC runs, sites, geometry, sampler acceptance, conformation and the GCMC on/off FEP A/B | see each `context.toml` |

## Data

Per-system data directories and files over 2 MB are not in git. `DATA_MANIFEST.tsv`
lists every one with its size and sha256, and a copy is on thira at
`/work/ben/gcmc-miel/<path>`. Absolute paths inside some Snakefiles still point
at `/home/ben/code/al_mace/datasets/claimcheck` and `/work/ben/...`; making each
project self-contained is listed in `PLAN.md`.

## Working rules

The al_mace and z-ml rules apply: every experiment registers its claims in its
`context.toml` before the data exist, runs only through Snakemake, includes the
claimcheck rules, and reports a p value, an interval with its resampling unit,
and R2.
