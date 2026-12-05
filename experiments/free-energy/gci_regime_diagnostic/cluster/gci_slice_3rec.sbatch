#!/usr/bin/env bash
#SBATCH --job-name=gci-slice-3rec
#SBATCH --array=0-107%16
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --gres=gpu:1
#SBATCH --time=02:00:00
#SBATCH --partition=all
#SBATCH --output=/work/ben/gci_regime_diagnostic/logs/slice_%A_%a.out
#SBATCH --error=/work/ben/gci_regime_diagnostic/logs/slice_%A_%a.err

set -euo pipefail

export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-2}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-2}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-2}"

WORK_ROOT="${STAGE_B_WORK_ROOT:-/work/ben/gci_regime_diagnostic}"
TASKS_TSV="${STAGE_B_TASKS_TSV:-${WORK_ROOT}/stage_b_tasks.tsv}"
CSBRT_DIR="${STAGE_B_CSBRT_DIR:-${WORK_ROOT}/scripts}"
LOCH_PY="/home/aldo/miniforge3/envs/cry-loch-babel/bin/python"
export PATH="/home/aldo/miniforge3/envs/cry-loch-babel/bin:${PATH}"

if [ ! -f "$TASKS_TSV" ]; then
    echo "Missing tasks TSV: $TASKS_TSV" >&2
    exit 2
fi

ROW=$(awk -F'\t' -v tid="${SLURM_ARRAY_TASK_ID}" 'NR>1 && $1==tid {gsub(/\r/, ""); print; exit}' "$TASKS_TSV")
if [ -z "$ROW" ]; then
    echo "No row for task_id=${SLURM_ARRAY_TASK_ID} in $TASKS_TSV" >&2
    exit 2
fi

IFS=$'\t' read -r TASK_ID RECEPTOR_ID PREFIX WINDOW_INDEX TARGET_B PRMTOP RST7 CX CY CZ RADIUS NUM_GHOSTS SEED OUTDIR <<< "$ROW"

echo "host=$(hostname) gpu=${CUDA_VISIBLE_DEVICES:-unset} task=${TASK_ID} receptor=${RECEPTOR_ID} win=${WINDOW_INDEX} B=${TARGET_B}"
nvidia-smi --query-gpu=name,driver_version,memory.free --format=csv,noheader || true

mkdir -p "$OUTDIR" "${WORK_ROOT}/logs"
cd "$CSBRT_DIR"

"$LOCH_PY" -u gci_window.py \
    --prmtop "$PRMTOP" \
    --rst7 "$RST7" \
    --output-dir "$OUTDIR" \
    --prefix "$PREFIX" \
    --window-index "$WINDOW_INDEX" \
    --sphere-centre "$CX" "$CY" "$CZ" \
    --sphere-radius "$RADIUS" \
    --num-ghosts "$NUM_GHOSTS" \
    --target-b "$TARGET_B" \
    --seed "$SEED" \
    --cycles 125 \
    --attempts 400 \
    --md-steps 4000 \
    --report-interval 500 \
    --trajectory-stride 25 \
    --gcmc-platform cuda \
    --md-platform cuda
