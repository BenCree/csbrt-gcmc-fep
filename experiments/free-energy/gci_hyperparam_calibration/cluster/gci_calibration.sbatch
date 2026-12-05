#!/usr/bin/env bash
#SBATCH --job-name=gci-cal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --gres=gpu:1
#SBATCH --time=02:00:00
#SBATCH --partition=all
#SBATCH --output=/work/ben/gci_hyperparam_calibration/logs/cal_%A_%a.out
#SBATCH --error=/work/ben/gci_hyperparam_calibration/logs/cal_%A_%a.err

set -euo pipefail

export OMP_NUM_THREADS=2
export MKL_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2

WORK_ROOT="${GCI_CAL_WORK_ROOT:-/work/ben/gci_hyperparam_calibration}"
SCRIPT_DIR="${WORK_ROOT}/scripts"
INPUT_DIR="${WORK_ROOT}/inputs"
RUN_DIR="${WORK_ROOT}/runs"
LOCH_PY="/home/aldo/miniforge3/envs/cry-loch-babel/bin/python"
export PATH="/home/aldo/miniforge3/envs/cry-loch-babel/bin:${PATH}"

mkdir -p "${WORK_ROOT}/logs" "${INPUT_DIR}" "${RUN_DIR}/bulk" "${RUN_DIR}/hs001"
echo "host=$(hostname) task=${SLURM_ARRAY_TASK_ID:-0} gpus=${CUDA_VISIBLE_DEVICES:-unset}"
nvidia-smi --query-gpu=index,name,driver_version,memory.free --format=csv,noheader || true

TASK_ID="${SLURM_ARRAY_TASK_ID:-0}"
cd "${SCRIPT_DIR}"

if [ "${TASK_ID}" -lt 8 ]; then
    SEED_IDX="${TASK_ID}"
    (
        flock -x 200
        if [ ! -f "${INPUT_DIR}/bulk_tip3p_restrained.prmtop" ] || [ ! -f "${INPUT_DIR}/bulk_tip3p_permeable.rst7" ]; then
            "${LOCH_PY}" -u build_bulk_tip3p_box.py \
                --output-dir "${INPUT_DIR}" \
                --platform cuda \
                --seed 20261205
        fi
    ) 200>"${INPUT_DIR}/.bulk_prep.lock"

    "${LOCH_PY}" -u run_bulk_tip3p_sweep.py \
        --seed-index "${SEED_IDX}" \
        --restrained-prmtop "${INPUT_DIR}/bulk_tip3p_restrained.prmtop" \
        --restrained-rst7 "${INPUT_DIR}/bulk_tip3p_restrained.rst7" \
        --permeable-prmtop "${INPUT_DIR}/bulk_tip3p_permeable.prmtop" \
        --permeable-rst7 "${INPUT_DIR}/bulk_tip3p_permeable.rst7" \
        --output-dir "${RUN_DIR}/bulk" \
        --cycles 100 \
        --attempts 1000 \
        --md-steps 1000 \
        --permeable-cycles 80 \
        --permeable-attempts 400 \
        --permeable-md-steps 4000 \
        --gcmc-platform cuda \
        --md-platform cuda
elif [ "${TASK_ID}" -lt 16 ]; then
    SEED_IDX="$((TASK_ID - 8))"
    MODE="neq_fast"
elif [ "${TASK_ID}" -lt 24 ]; then
    SEED_IDX="$((TASK_ID - 16))"
    MODE="neq_slow"
elif [ "${TASK_ID}" -lt 32 ]; then
    SEED_IDX="$((TASK_ID - 24))"
    MODE="grid_05"
elif [ "${TASK_ID}" -lt 40 ]; then
    SEED_IDX="$((TASK_ID - 32))"
    MODE="grid_80_400"
else
    SEED_IDX="$((TASK_ID - 40))"
    MODE="grid_80_2000"
fi

if [ "${TASK_ID}" -ge 8 ]; then
    "${LOCH_PY}" -u run_hs001_calibration.py \
        --mode "${MODE}" \
        --seed-index "${SEED_IDX}" \
        --prmtop "${INPUT_DIR}/ev71_2a_x7259a_uvt2.prmtop" \
        --rst7 "${INPUT_DIR}/ev71_2a_x7259a_uvt2.rst7" \
        --output-dir "${RUN_DIR}/hs001" \
        --gcmc-platform cuda \
        --md-platform cuda
fi
