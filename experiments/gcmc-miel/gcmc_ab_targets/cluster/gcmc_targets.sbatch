#!/bin/bash
# GCMC water placement in the hidden-hit bench receptors. One array task is one target.
#
# QUESTION. The water A/B across the bench targets needs GCMC waters in each bench receptor, and
# PLAN.md carries its cost as "NOT MEASURED". This places them and times it, so the four-arm A/B
# (dry, crystal, GCMC, MD-equilibrated) can be priced before it is committed to.
#
# PROTOCOL, the same as gcmc_md_water's, which is the one that has run here:
#   code/gcmc_apo.py from gcmc_md_water, by absolute path on the cluster, never copied.
#   --solute ca-restrain, k = 100 kJ/mol/nm^2 on C-alpha; standard sampler; 8 A sphere centred on
#   the union of the crystal ligands of the series (site.sdf, written by scripts/make_site_sdf.py,
#   so the sphere and the docking box see the same pocket); 200 ghosts.
#   Equilibration UNTIL THE WATER NUMBER IS FLAT (Ben, 2026-09-26: "make sure water number is
#   equilibrated"): blocks of EQUIL_BLOCK cycles until two consecutive block means differ by at
#   most 0.5 waters, capped at N_EQUIL_MAX cycles or EQUIL_MAX_HOURS.
#   No plain-MD stage here: that is the fourth arm of the A/B and is priced separately.
#
# UNITS. A cycle is 20 Monte Carlo moves and 400 MD steps at 2 fs, so 0.8 ps of dynamics per
# production cycle. Occupancy is the share of production cycles in which a site is occupied.
#
# COST. Unknown, which is why this runs. gcmc_md_water measured 0.2 to 11.7 h per 500 equilibration
# cycles across 15 PLA15 pockets, a 60-fold spread driven by system size, so a bench receptor has to
# be measured rather than interpolated. The validation task runs ONE target at toy length first.
#
# Not set -e. Idempotent: a target with a complete sites.csv and timing.json is skipped.
#SBATCH --job-name=gcmc_targets
#SBATCH --partition=all
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=48:00:00
#SBATCH --output=/work/ben/gcmc_ab_targets/logs/gcmc_%A_%a.out
set -uo pipefail
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
ROOT=${ROOT:-/work/ben/gcmc_ab_targets}
# PREP IS NOT UNDER ROOT. The cost run overrides ROOT so its outputs cannot be mistaken for the
# campaign's, and on 2026-11-12 that moved the input directory with it: the task found no targets,
# printed "task 0 beyond 0 targets" and exited 0. One staged copy of the inputs, many run roots.
PREP=${PREP:-/work/ben/gcmc_ab_targets/prepared}
PY=$HOME/miniforge3/envs/grand/bin/python
CODE=/work/ben/gcmc-miel/gcmc_md_water/code
N_EQUIL=${N_EQUIL:-500}
N_PROD=${N_PROD:-500}
EQUIL_BLOCK=${EQUIL_BLOCK:-250}
N_EQUIL_MAX=${N_EQUIL_MAX:-5000}
EQUIL_MAX_HOURS=${EQUIL_MAX_HOURS:-24}

[ -d "$PREP" ] || { echo "FAIL: PREP=$PREP does not exist. Nothing was staged."; exit 2; }
mapfile -t TARGETS < <(cd "$PREP" && ls -d */ 2>/dev/null | tr -d / | sort)
# An empty input directory is a staging failure, not an array task to skip. Exiting 0 here is how
# a run with no inputs at all passed for being out of range.
[ "${#TARGETS[@]}" -gt 0 ] || { echo "FAIL: no target directories under $PREP"; exit 2; }
I=${SLURM_ARRAY_TASK_ID:-0}
if [ "$I" -ge "${#TARGETS[@]}" ]; then echo "task $I beyond ${#TARGETS[@]} targets"; exit 0; fi
T=${TARGETS[$I]}
OUT=$ROOT/runs/$T
mkdir -p "$OUT"
echo "task $I -> $T on $(hostname), $(date -Is), n_equil=$N_EQUIL n_prod=$N_PROD root=$ROOT"
nvidia-smi --query-gpu=name --format=csv,noheader
if [ -s "$OUT/sites.csv" ] && [ -s "$OUT/timing.json" ]; then echo "$T complete, skipping"; exit 0; fi

START=$(date +%s)
$PY "$CODE/gcmc_apo.py" \
  --receptor-pdb "$PREP/$T/receptor.pdb" \
  --autobox-sdf  "$PREP/$T/site.sdf" \
  --out "$OUT/sites.csv" --timing "$OUT/timing.json" \
  --trace "$OUT/trace.csv" --final-pdb "$OUT/waters_final.pdb" \
  --solute ca-restrain \
  --sampler standard --radius 8.0 --n-ghosts 200 \
  --n-equil "$N_EQUIL" --n-prod "$N_PROD" \
  --equil-until-settled --equil-block "$EQUIL_BLOCK" \
  --n-equil-max "$N_EQUIL_MAX" --equil-max-hours "$EQUIL_MAX_HOURS" \
  --pymser-python $HOME/miniforge3/envs/mdwater/bin/python \
  --equil-moves-per-cycle 50 --equil-md-steps-per-cycle 1000 \
  --moves-per-cycle 20 --md-steps-per-cycle 400 \
  --seed 20260919
echo "rc=$?  elapsed $(( $(date +%s) - START ))s"
exit 0
