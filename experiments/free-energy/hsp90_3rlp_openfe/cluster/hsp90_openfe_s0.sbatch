#!/bin/bash
#SBATCH --job-name=hsp90-of-s0
#SBATCH --output=/work/ben/hsp90_3rlp_openfe/logs/%x_%A_%a.out
#SBATCH --error=/work/ben/hsp90_3rlp_openfe/logs/%x_%A_%a.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --exclude=g0,g1,m0,h0,h1,i0,i1,j0,j1
#
# Calibrated 0.5 ns Loch GCMC S0 runs (2,000 attempts/cycle, 0.2 ps cadence) for
# cmpd_9 (reps 1..3), cmpd_12 (reps 1..3), and cmpd_16 (reps 1..2) across 8 GPUs.
set -euo pipefail

ROOT=/work/ben/hsp90_3rlp_openfe
SCRIPTS="$ROOT/csbrt_src"
MANIFEST="$ROOT/manifests/s0_8_tasks.tsv"

: "${SLURM_ARRAY_TASK_ID:?submit as --array=0-7%8}"
[ -f "$MANIFEST" ] || { echo "Missing manifest $MANIFEST" >&2; exit 2; }

row="$(awk -F '\t' -v t="$SLURM_ARRAY_TASK_ID" 'NR > 1 && $1 == t {gsub(/\r/, ""); print; exit}' "$MANIFEST")"
[ -n "$row" ] || { echo "No row for task $SLURM_ARRAY_TASK_ID in $MANIFEST" >&2; exit 2; }

TASK="$(printf '%s' "$row" | cut -f1)"
S0_ID="$(printf '%s' "$row" | cut -f2)"
SLUG="$(printf '%s' "$row" | cut -f4)"
REP="$(printf '%s' "$row" | cut -f5)"
EQ_SEED="$(printf '%s' "$row" | cut -f6)"
PROD_SEED="$(printf '%s' "$row" | cut -f7)"

PREP_DIR="$ROOT/prep/$SLUG"
S0_DIR="$ROOT/s0_slice/$SLUG/rep${REP}"
EQ_DIR="$S0_DIR/eq"
PROD_DIR="$S0_DIR/prod"
mkdir -p "$EQ_DIR" "$PROD_DIR"

export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYTHONPATH="$SCRIPTS${PYTHONPATH:+:$PYTHONPATH}"
set +u
source /home/moshe/miniforge3/etc/profile.d/conda.sh
conda activate /home/moshe/miniforge3/envs/cry-loch-babel
export PATH="/home/moshe/miniforge3/envs/cry-loch-babel/bin:$PATH"
export AMBERHOME="/home/moshe/miniforge3/envs/cry-loch-babel"
set -u

SOLV_TOP="$PREP_DIR/hsp90_${SLUG}_solvated.prmtop"
SOLV_RST="$PREP_DIR/hsp90_${SLUG}_solvated.inpcrd"
[ -f "$SOLV_TOP" ] && [ -f "$SOLV_RST" ] || { echo "Missing solvated prep for $SLUG in $PREP_DIR" >&2; exit 2; }

echo "[hsp90-of-s0] task=$TASK id=$S0_ID slug=$SLUG rep=$REP eq_seed=$EQ_SEED prod_seed=$PROD_SEED"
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
[ -f "$EQ_TOP" ] && [ -f "$EQ_RST" ] || { echo "Missing equilibrated handoff for $SLUG rep $REP" >&2; exit 2; }

echo "[hsp90-of-s0] Running calibrated 0.5 ns GCMC production (2000 attempts/cycle, 0.2 ps cadence)"
python -u "$SCRIPTS/ev71_production.py" \
  --prmtop "$EQ_TOP" \
  --rst7 "$EQ_RST" \
  --output-dir "$PROD_DIR" \
  --prefix "hsp90_${SLUG}" \
  --seed "$PROD_SEED" \
  --cycles 2500 \
  --md-steps 100 \
  --attempts 2000 \
  --batch-size 500 \
  --report-interval 500 | tee "$PROD_DIR/production.stdout.log"

echo "[hsp90-of-s0] $S0_ID ($SLUG rep$REP) COMPLETE"
