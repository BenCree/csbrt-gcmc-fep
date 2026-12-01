# FEP hyperparameter sweep: handoff to the GPU workstation / cluster

Written 2026-11-28. Branch `claude/magical-noether-ich1wi`, PR
[BenCree/csbrt-gcmc-fep#1](https://github.com/BenCree/csbrt-gcmc-fep/pull/1).
Nothing in the sweep has been run yet: the session that built it had no Slurm, GPU
or somd2 and none of the cluster data. Only the launcher's `--dry-run` and the
summariser on synthetic data were exercised.

## 0. Read first: the free-leg frame fix

FEP runs made before the fix in `csbrt/src/csbrt/prepare_fep.py` (one merge per leg,
`build_leg_merge()`) put the free-leg ligand in the wrong frame: either 31 A from the nearest
water or overlapping water, giving a wrong dG_free and DDG, with no error raised. The fix is
merged on this branch but is **not on `main`**. Before the sweep:

1. Confirm every copy of `prepare_fep.py` on the cluster has the fix
   (`handover/HPC_INSTRUCTIONS.md` section 2: find all copies and compare hashes).
2. Confirm each prepared edge's `fep_preparation.complete.json` contains `frame_check`, passing on both legs.
3. Establish which code the GCMC A/B campaign and the standard replicates actually ran. If it
   predates the fix, the A/B conclusion above may be affected and should be re-examined before
   it is relied on.

## 1. Why a sweep, and what it should (not) test

The EV-A71 2A pyrrolidine A/B of Loch GCMC on vs off inside the FEP (44 edges paired,
3 replicates per arm, 2.5 ns x 11 windows) found GCMC does not improve anything:

| Observation | Value |
| --- | --- |
| Median \|cycle closure\|, off / on / permuted null | 0.763 / 0.722 / 1.122 kcal/mol |
| Cycles improved by GCMC | 3 of 8, error bars cross zero |
| Between-arm change vs within-arm replicate range (G3, edges) | rho 0.60, CI [0.34, 0.80] |
| Same for closure (C1, cycles) | rho 0.76, CI [0.04, 1.00] |
| Free-leg on-minus-off (neither arm samples water) | as large as the bound-leg difference |
| Median MBAR edge uncertainty vs median replicate range | 0.069 vs 0.33 kcal/mol (~5x too small) |
| Edges moving 4-12 kcal/mol between seeds | 4 of 51, formal error ~0.069 |
| GCMC cost | ~3x bound-leg time (3.12 h vs 1.01 h) |

Reading: the **seed noise is larger than any GCMC effect**, so tuning GCMC settings
cannot be resolved until the replicate spread shrinks. Hence the sweep is staged:
first the settings that should reduce seed noise (no GCMC), then GCMC settings.

Caveats on the A/B itself:
- Both arms start from a bound frame that already carries equilibrated waters
  (`fep_edge.slurm`: "GCMC is off by default (waters already placed)"). The A/B only
  tests re-sampling during the lambda windows, **not waters vs no waters**. A genuine
  no-waters arm needs a bound frame with waters stripped; the sweep does not do that.
- The frequency-ladder correlation (S2, rho -0.73) is probably an artefact: the 1 ps
  baseline has zero difference from itself by construction.
- The mechanism check (G2, effect vs hydration change) has only 6 edges with a
  hydration score, so it is unverifiable (CI [0, 1]).

## 2. What was built

Both files live in `csbrt/src/csbrt/` and are committed on the branch.

- `submit_fep_hparam_sweep.sh`: builds a grid, writes one somd2 config per point
  (inheriting everything not swept from `somd2_config.yaml`), and calls
  `submit_fep_edges.sh` once per point and replicate, with run roots
  `<sweep-root>/<point>__rep<N>`. `--no-aggregate` is set (no network fit per run).
  - Arms: `nowater` (`--without-gcmc`), `gcmc` (`--with-gcmc`); default both.
  - somd2 axes: `--runtimes`, `--num-lambdas`, `--timesteps`, `--rex`,
    `--energy-freqs`. GCMC axes (gcmc arm only): `--gcmc-radii`,
    `--gcmc-num-waters`, `--gcmc-bulk-probs`. Values are comma-separated.
  - `--replicates N` (default 3), `--batch`, `--partition/--account/--qos`, `--dry-run`.
- `summarise_fep_hparam_sweep.py <sweep_root> [--baseline POINT] [--csv out.csv]`:
  per point, the median replicate range (seed noise), the median |shift| from the
  baseline, how many edges have shift > replicate range, and the worst adjacent-window
  overlap. Reads `analysis.json` and counts energy parquets; never trusts exit status.
  Default baseline is the first `nowater*` point alphabetically, so pass `--baseline`.

## 3. Set up on the workstation

```bash
git clone https://github.com/BenCree/csbrt-gcmc-fep.git && cd csbrt-gcmc-fep
git checkout claude/magical-noether-ich1wi
PIPE=$PWD/csbrt/src/csbrt          # or your existing checkout; pull this branch into it
```

- Environment: the Slurm scripts activate `$FEP_ENV` (default `automated-fep`) via
  `$HOME/miniforge3/bin/mamba`. Spec: `csbrt/src/csbrt/environment-fep.yml`
  (unified alternative: `csbrt/environment.yml`, see `csbrt/README.md`).
- `submit_fep_edges.sh` runs `sync_pipeline.py` against GitHub `main` before
  submitting; the sweep launcher sets `CSBRT_SYNC=0` so it will not overwrite this
  branch's scripts. Keep it that way unless the branch is merged.
- Existing inputs: `$RUNS/fep_manifest.tsv` (52 edges, columns
  `index edge_id state_a state_b prep_a prep_b bound_prmtop bound_rst7`),
  `somd2_config.yaml` or your `~/somd2_rex.yaml`.
- Bound frames are the medoid frames, so the receptor conformation is fixed.

## 4. Run it

### 4.0 Choose edges and build a small manifest
Use the 4 noisy edges (>2 kcal/mol between seeds on the standard arm) plus 2-3
quiet ones. Rows must be renumbered from 0 (`fep_edge.slurm` requires
`index == SLURM_ARRAY_TASK_ID`, else "manifest index mismatch").

```bash
RUNS=$HOME/cry/project_2/runs
head -1 $RUNS/fep_manifest.tsv > $RUNS/hp_edges.tsv
grep -E "<noisy1>|<noisy2>|<noisy3>|<noisy4>|<quiet1>|<quiet2>" $RUNS/fep_manifest.tsv \
  | awk -F'\t' 'BEGIN{OFS="\t"} {$1=NR-1; print}' >> $RUNS/hp_edges.tsv
```

### 4.1 Check GPU memory first
REX keeps every replica resident on the GPU, so memory scales with `num_lambda`.
Run one bound leg at `num_lambda 16` with REX and read the somd2 estimate:
```bash
grep -E "Memory per replica|Estimated memory usage" <leg>/runner.stdout.log
```
If it exceeds the card, drop `16` from `--num-lambdas`. With more than one GPU,
`num_lambda` must be divisible by the GPU count (`somd2/runner/_repex.py:95`).

### 4.2 Stage 1: seed-noise reducers, no GCMC
12 tasks per edge-set (4 points x 3 replicates), each ~2 GPU-hours per edge.
```bash
cd $PIPE
bash submit_fep_hparam_sweep.sh --manifest $RUNS/hp_edges.tsv --sweep-root $RUNS/hp1 \
  --arms nowater --rex false,true --num-lambdas 11,16 --replicates 3 --batch 4 \
  --partition <P> --account <A> --dry-run      # remove --dry-run to submit
python summarise_fep_hparam_sweep.py $RUNS/hp1 \
  --baseline nowater_rt5ns_nl11_ts4fs_rexfalse_ef10ps --csv hp1.csv
```
Also worth adding as a later axis: `--runtimes "2.5 ns,5 ns"` and
`--timesteps "2 fs,4 fs"`. Note `--batch` throttles concurrent GPUs, one per task;
it does not change per-task memory.

### 4.3 Stage 2: GCMC, only if stage 1 gives a quieter baseline
Take the best stage-1 setting and run both arms at it:
```bash
bash submit_fep_hparam_sweep.sh --manifest $RUNS/hp_edges.tsv --sweep-root $RUNS/hp2 \
  --arms nowater,gcmc --rex <best> --num-lambdas <best> \
  --gcmc-radii "6 A,10 A" --gcmc-num-waters 20,45 --replicates 3 --batch 4 \
  --partition <P> --account <A>
```
Default GCMC settings are radius 10 A, 45 waters, bulk-sampling probability 0.0,
standard volume 30.345 A^3, excess chemical potential -6.09 kcal/mol.

## 5. How to read the result

A point is only interesting if its median replicate range is **smaller than the
baseline's**, or its shift exceeds its own replicate range on a clear majority of
edges. A shift inside the replicate range is indistinguishable from re-running the
seed (the same discriminator as G3/C1 above). Use cycle closure as a second check if
the edge subset forms cycles.

## 6. Verify by artefact, not exit status
somd2 can exit 0 with every window dead. `run_fep_leg.py` refuses to publish
`fep_leg.complete.json` unless the parquet count equals `num_lambda`. Also:
```bash
python -m csbrt.audit_fep_network $RUNS --glob 'hp1/*'      # incomplete edges, which lambdas to rerun
find $RUNS/hp1 -name 'energy_traj_*.parquet' | wc -l        # expect points x reps x edges x 2 legs x num_lambda
grep -c "Mixing replicas" <rex-run>/free/runner.stdout.log  # ~runtime/energy_frequency when REX engaged
```
Known edge case: `x7317a_to_x7427a` loses free-leg windows to a minimisation failure
(12 dummy atoms on rotatable sp3 bonds); REX does not fix it. Avoid it as a sweep edge
or expect incomplete runs.

## 7. Open questions to check on the workstation
1. **Do replicates actually differ without REX?** `docs/rex_hpc_commands.md` says
   `randomise_velocities` only fires during REX cycles, so no-REX replicates may start
   from identical velocities. Confirm against your somd2 version before trusting a
   no-REX replicate range (it may be an underestimate).
2. Whether `somd2` exposes a seed option in your version; if so, wire it into the
   per-replicate config in `submit_fep_hparam_sweep.sh`.
3. A true waters vs no-waters arm (stripped frame) is not implemented.
4. The GPU/memory ceiling for `num_lambda 16` + REX on bound legs.
