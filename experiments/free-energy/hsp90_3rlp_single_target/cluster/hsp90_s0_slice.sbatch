#!/bin/bash
#SBATCH --job-name=hsp90-s0
#SBATCH --output=/work/ben/hsp90_3rlp_single_target/logs/%x_%A_%a.out
#SBATCH --error=/work/ben/hsp90_3rlp_single_target/logs/%x_%A_%a.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --exclude=g0,g1,m0,h0,h1,i0,i1,j0,j1
#
# Pre-perturbation Loch GCMC equilibration + production for the 3 Stage-1 state_a
# ligands (cmpd_9, cmpd_12, cmpd_16) used by gcmc_seeded slice tasks.
set -euo pipefail

ROOT=/work/ben/hsp90_3rlp_single_target
SCRIPTS="$ROOT/scripts"
LIGS=(cmpd_9 cmpd_12 cmpd_16)
EQ_SEEDS=(20261231 20261232 20261233)
PROD_SEEDS=(20261241 20261242 20261243)

: "${SLURM_ARRAY_TASK_ID:?submit as --array=0-2}"
SLUG="${LIGS[$SLURM_ARRAY_TASK_ID]}"
EQ_SEED="${EQ_SEEDS[$SLURM_ARRAY_TASK_ID]}"
PROD_SEED="${PROD_SEEDS[$SLURM_ARRAY_TASK_ID]}"

PREP_DIR="$ROOT/prep/gcmc_seeded/$SLUG"
S0_DIR="$ROOT/s0_slice/$SLUG/rep1"
EQ_DIR="$S0_DIR/eq"
PROD_DIR="$S0_DIR/prod"
mkdir -p "$EQ_DIR" "$PROD_DIR"

export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
set +u
source /home/moshe/miniforge3/etc/profile.d/conda.sh
conda activate /home/moshe/miniforge3/envs/cry-loch-babel
export PATH="/home/moshe/miniforge3/envs/cry-loch-babel/bin:$PATH"
export AMBERHOME="/home/moshe/miniforge3/envs/cry-loch-babel"
set -u

SOLV_TOP="$PREP_DIR/hsp90_${SLUG}_solvated.prmtop"
SOLV_RST="$PREP_DIR/hsp90_${SLUG}_solvated.inpcrd"
[ -f "$SOLV_TOP" ] && [ -f "$SOLV_RST" ] || { echo "Missing solvated prep for $SLUG" >&2; exit 2; }

echo "[hsp90-s0] Equilibrating $SLUG (seed=$EQ_SEED)"
python -u "$SCRIPTS/ev71_equilibrate.py" \
  --prmtop "$SOLV_TOP" \
  --rst7 "$SOLV_RST" \
  --output-dir "$EQ_DIR" \
  --prefix "hsp90_${SLUG}" \
  --seed "$EQ_SEED" \
  --uvt1-cycles 50 \
  --uvt1-attempts 500 \
  --uvt1-md-steps 5 \
  --uvt1-report-interval 50 \
  --npt-steps 50000 \
  --npt-report-interval 2500 \
  --uvt2-cycles 50 \
  --uvt2-attempts 200 \
  --uvt2-md-steps 500 \
  --uvt2-report-interval 500

EQ_TOP="$EQ_DIR/hsp90_${SLUG}_uvt2.prmtop"
EQ_RST="$EQ_DIR/hsp90_${SLUG}_uvt2.rst7"
[ -f "$EQ_TOP" ] && [ -f "$EQ_RST" ] || { echo "Missing equilibrated handoff for $SLUG" >&2; exit 2; }

echo "[hsp90-s0] Production GCMC 0.5 ns at 0.2 ps cadence for $SLUG (seed=$PROD_SEED)"
python -u "$SCRIPTS/ev71_production.py" \
  --prmtop "$EQ_TOP" \
  --rst7 "$EQ_RST" \
  --output-dir "$PROD_DIR" \
  --prefix "hsp90_${SLUG}" \
  --seed "$PROD_SEED" \
  --cycles 250 \
  --md-steps 1000 \
  --attempts 100 \
  --batch-size 50 \
  --report-interval 500

echo "[hsp90-s0] $SLUG COMPLETE"
