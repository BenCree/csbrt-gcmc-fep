#!/bin/bash
# Loch GCMC water clusters for the bound-leg end states of the FEP A/B.
#
# QUESTION. Where does loch put water around each ligand in the EV-A71 2A FEP,
# and how often: the input to comparing those placements with the deposited
# crystal waters. One array task is one (replicate, edge, lambda) window.
#
# METHOD. /work/ben/fep_ab/scripts/ev71_postprocess.py, unmodified: images and
# C-alpha aligns the production DCD to its first frame, shifts loch's inactive
# ghost waters after imaging and excludes them frame by frame, then clusters the
# water oxygens within 10 A of the ligand by GRAND's average linkage at 2.4 A.
# It writes <prefix>-lig-clusts.pdb with the occupancy (observations / frames)
# in both the occupancy and B-factor columns. Run in cry-loch-babel, the
# environment the FEP pipeline itself used (loch 2025.2.0, mdtraj 1.11.1,
# scipy 1.18.0), so the analysis reads the runs with the code that wrote them.
#
# UNITS. 25 production frames per window, so occupancy moves in steps of 0.04.
# Coordinates are in the aligned frame of the trajectory's first frame, NOT the
# crystal frame; a comparison with deposited waters must superpose first.
#
# COST. Measured on the validation tasks before the full array; CPU only.
#
# Not set -e: one window failing must not take the array down. Idempotent: the
# script skips a window whose completion marker matches its signature.
#SBATCH --job-name=gcmcab_pp
#SBATCH --partition=all
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=/work/ben/fep_ab/postprocess/logs/pp_%A_%a.out
set -uo pipefail
PY=/home/moshe/miniforge3/envs/cry-loch-babel/bin/python
SCRIPTS=/work/ben/fep_ab/scripts
TASKS=${TASKS:?TASKS must name the task table}
I=${SLURM_ARRAY_TASK_ID:?}
ROW=$(awk -F, -v i="$I" 'NR > 1 && $1 == i' "$TASKS" | tr -d '\r')
if [ -z "$ROW" ]; then echo "task $I not in $TASKS"; exit 0; fi
IFS=, read -r _ ARM REP EDGE LAMBDA RUNDIR OUTDIR PREFIX <<< "$ROW"
echo "task $I -> $ARM $REP $EDGE lambda $LAMBDA on $(hostname), $(date -Is)"
mkdir -p "$OUTDIR"
cd "$SCRIPTS" && "$PY" ev71_postprocess.py \
  --topology "$RUNDIR/system0.pdb" \
  --trajectory "$RUNDIR/traj_${LAMBDA}.dcd" \
  --ghost-file "$RUNDIR/gcmc_ghosts_${LAMBDA}.txt" \
  --output-dir "$OUTDIR" --prefix "$PREFIX" --ligand-resname LIG
echo "rc=$?"
exit 0
