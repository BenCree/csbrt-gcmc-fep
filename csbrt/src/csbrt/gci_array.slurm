#!/usr/bin/env bash
#SBATCH --job-name=csbrt-gci-win
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00

# Parallel Slurm array worker for Grand Canonical Integration (GCI) on Loch.
# Maps SLURM_ARRAY_TASK_ID in [0 .. (N_REPLICAS * 36 - 1)] to (replica, window_idx),
# cutting a 6-replica x 36-window campaign from ~6 sequential GPU-weeks to ~6 hours.

set -euo pipefail

PIPE="${PIPE:?PIPE must point to csbrt/src/csbrt}"
PRMTOP="${PRMTOP:?PRMTOP required}"
RST7="${RST7:?RST7 required}"
PREFIX="${PREFIX:?PREFIX required}"
RUN_ROOT="${RUN_ROOT:?RUN_ROOT required}"
CENTRE_X="${CENTRE_X:?CENTRE_X required}"
CENTRE_Y="${CENTRE_Y:?CENTRE_Y required}"
CENTRE_Z="${CENTRE_Z:?CENTRE_Z required}"
RADIUS="${RADIUS:?RADIUS required}"
NUM_GHOSTS="${NUM_GHOSTS:?NUM_GHOSTS required}"
SMOKE="${SMOKE:-0}"
BASE_SEED="${BASE_SEED:-20260714}"
GCI_ENV="${GCI_ENV:-csbrt}"

# Activate conda/mamba environment cleanly under set +u
if [ -x "$HOME/miniforge3/bin/mamba" ]; then
  set +u
  eval "$("$HOME/miniforge3/bin/mamba" shell hook --shell bash)"
  mamba activate "$GCI_ENV"
  set -u
fi

B_LADDER=(
  -30    -28.5  -27    -25.5  -24    -22.5
  -22    -21.5  -21    -20.5  -20    -19.5  -19    -18.5  -18
  -17.75 -17.5  -17.25 -17.125 -17
  -16.75 -16.5  -16.25 -16
  -15.5  -15    -14.5  -14    -13.5  -13
  -11.5  -10    -8.5   -7     -5.5   -4
)
N_WIN="${#B_LADDER[@]}"

TASK_ID="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID required}"
REP_IDX=$(( TASK_ID / N_WIN + 1 ))
WIN_IDX=$(( TASK_ID % N_WIN ))
TARGET_B="${B_LADDER[$WIN_IDX]}"
REP_SEED=$(( BASE_SEED + (REP_IDX - 1) * 10000 ))

OUT_DIR=$(printf "%s/rep%d/window_%02d_B%s" "$RUN_ROOT" "$REP_IDX" "$WIN_IDX" "$TARGET_B")
mkdir -p "$OUT_DIR"

SCHEDULE=()
if [ "$SMOKE" = "1" ]; then
  SCHEDULE=(--cycles 10 --attempts 400 --md-steps 200 --report-interval 100)
fi

echo "[gci_array] task=$TASK_ID -> rep=$REP_IDX (seed=$REP_SEED), win=$WIN_IDX (B=$TARGET_B) -> $OUT_DIR"

python -u "$PIPE/gci_window.py" \
  --prmtop "$PRMTOP" \
  --rst7 "$RST7" \
  --output-dir "$OUT_DIR" \
  --prefix "$PREFIX" \
  --window-index "$WIN_IDX" \
  --sphere-centre "$CENTRE_X" "$CENTRE_Y" "$CENTRE_Z" \
  --sphere-radius "$RADIUS" \
  --num-ghosts "$NUM_GHOSTS" \
  --target-b "$TARGET_B" \
  --seed "$REP_SEED" \
  "${SCHEDULE[@]}"
