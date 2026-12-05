#!/usr/bin/env bash
#SBATCH --job-name=gci-rex-hs001
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --gres=gpu:2
#SBATCH --time=02:00:00
#SBATCH --partition=all
#SBATCH --exclude=g0,g1
#SBATCH --output=/work/ben/gci_regime_diagnostic/logs/rex_hs001_%j.out
#SBATCH --error=/work/ben/gci_regime_diagnostic/logs/rex_hs001_%j.err

set -euo pipefail

export OMP_NUM_THREADS=2
export MKL_NUM_THREADS=2
export OPENBLAS_NUM_THREADS=2

WORK_ROOT="${STAGE_B_WORK_ROOT:-/work/ben/gci_regime_diagnostic}"
CSBRT_DIR="${WORK_ROOT}/scripts"
LOCH_PY="/home/aldo/miniforge3/envs/cry-loch-babel/bin/python"
export PATH="/home/aldo/miniforge3/envs/cry-loch-babel/bin:${PATH}"

PRMTOP="${WORK_ROOT}/inputs/ev71_2a/ev71_2a_x7259a_uvt2.prmtop"
RST7="${WORK_ROOT}/inputs/ev71_2a/ev71_2a_x7259a_uvt2.rst7"
OUTDIR="${WORK_ROOT}/runs/ev71_hs001_rex"

mkdir -p "$OUTDIR" "${WORK_ROOT}/logs"
echo "host=$(hostname) gpus=${CUDA_VISIBLE_DEVICES:-unset}"
nvidia-smi --query-gpu=index,name,driver_version,memory.free --format=csv,noheader || true

cd "$CSBRT_DIR"
"$LOCH_PY" -u gci_rex.py \
    --prmtop "$PRMTOP" \
    --rst7 "$RST7" \
    --output-dir "$OUTDIR" \
    --prefix ev71rex \
    --sphere-centre 13.7307 35.1863 42.4111 \
    --sphere-radius 4.0 \
    --b-values -30 -28.5 -27 -25.5 -24 -22.5 -22 -21.5 -21 -20.5 -20 -19.5 -19 -18.5 -18 -17.75 -17.5 -17.25 -17.125 -17 -16.75 -16.5 -16.25 -16 -15.5 -15 -14.5 -14 -13.5 -13 -11.5 -10 -8.5 -7 -5.5 -4 \
    --num-ghosts 100 \
    --cycles 125 \
    --attempts 400 \
    --md-steps 4000 \
    --swap-interval 1 \
    --gcmc-platform cuda \
    --md-platform cuda \
    --num-workers 4 \
    --devices 0,1 \
    --seed 20261205
