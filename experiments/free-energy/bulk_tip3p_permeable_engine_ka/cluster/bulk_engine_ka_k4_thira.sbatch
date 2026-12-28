#!/usr/bin/env bash
#SBATCH --job-name=p52_bulk_ka
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --array=0-17
#SBATCH --partition=all
# Exclude g0,g1 (11 GB RTX 2080 Ti, sm_75) per LAB.md cluster policy.
# Pack K = 4 homogeneous single-core tasks onto 1 GPU (--cpus-per-task=4 --gres=gpu:1)
# to avoid idle CPU charges under thira SLURM 1-week half-life fair-share scheduling:
#   Packs  0..5  (tasks  0..23): loch_12a_switch  (cry-loch-babel)
#   Packs  6..11 (tasks 24..47): grand_10a_dispon (gcmc_holo)
#   Packs 12..17 (tasks 48..71): loch_7p5a_somd2  (cry-loch-babel)
#SBATCH --exclude=g0,g1
#SBATCH --nice=50
#SBATCH --output=/work/ben/bulk_tip3p_permeable_engine_ka/logs/p52_pack_%A_%a.out
#SBATCH --error=/work/ben/bulk_tip3p_permeable_engine_ka/logs/p52_pack_%A_%a.err

set -uo pipefail

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

K_PACKED=4
GRES_GPU=1
PACK_ID="${SLURM_ARRAY_TASK_ID:-0}"
MAX_SLICE="${MAX_SLICE:-999}"

if (( PACK_ID >= MAX_SLICE )); then
  echo "Pack ${PACK_ID} >= MAX_SLICE ${MAX_SLICE}; skipping."
  exit 0
fi

WORK_ROOT="${P52_WORK_ROOT:-/work/ben/bulk_tip3p_permeable_engine_ka}"
CSBRT_DIR="${P52_CSBRT_DIR:-${WORK_ROOT}/csbrt_src/csbrt}"
TASKS_TSV="${P52_TASKS_TSV:-${WORK_ROOT}/cluster/bulk_engine_ka_72_tasks.tsv}"
CHECK_SCRIPT="${WORK_ROOT}/cluster/check_bulk_engine_ka.py"
RUN_SCRIPT="${WORK_ROOT}/scripts/run_bulk_engine_ka_task.py"

PACK_TMP="${WORK_ROOT}/tmp/job_${SLURM_ARRAY_JOB_ID:-0}_pack_${PACK_ID}"
mkdir -p "$PACK_TMP" "${WORK_ROOT}/cuda_cache" "${WORK_ROOT}/openmm_cache" "${WORK_ROOT}/logs" "${WORK_ROOT}/data/receipts" "${WORK_ROOT}/runs"
trap 'rm -rf "$PACK_TMP"' EXIT
export CUDA_CACHE_PATH="${WORK_ROOT}/cuda_cache"
export OPENMM_CACHE_DIR="${WORK_ROOT}/openmm_cache"

if [[ -x "/home/aldo/miniforge3/envs/cry-loch-babel/bin/python" ]]; then
  LOCH_PY="/home/aldo/miniforge3/envs/cry-loch-babel/bin/python"
elif [[ -x "/home/ben/miniforge3/envs/loch-gcmc/bin/python" ]]; then
  LOCH_PY="/home/ben/miniforge3/envs/loch-gcmc/bin/python"
else
  echo "ERROR: No Loch Python environment found on $(hostname)" >&2
  exit 2
fi

if [[ -x "/home/ben/miniforge3/envs/gcmc_holo/bin/python" ]]; then
  GRAND_PY="/home/ben/miniforge3/envs/gcmc_holo/bin/python"
elif [[ -x "/home/ben/miniforge3/envs/grand/bin/python" ]]; then
  GRAND_PY="/home/ben/miniforge3/envs/grand/bin/python"
else
  echo "ERROR: No Grand Python environment found on $(hostname)" >&2
  exit 2
fi

if [[ ! -f "$TASKS_TSV" ]]; then
  echo "ERROR: Missing tasks TSV at ${TASKS_TSV}" >&2
  exit 2
fi
if [[ ! -f "${CSBRT_DIR}/gci_common.py" || ! -f "${CSBRT_DIR}/ev71_loch_common.py" ]]; then
  echo "ERROR: Missing read-only csbrt copy under ${CSBRT_DIR}" >&2
  exit 2
fi

START_TID=$(( PACK_ID * K_PACKED ))
END_TID=$(( START_TID + K_PACKED - 1 ))

if (( PACK_ID >= 6 && PACK_ID <= 11 )); then
  PACK_PY="$GRAND_PY"
else
  PACK_PY="$LOCH_PY"
fi

echo "host=$(hostname) pack=${PACK_ID} tasks=${START_TID}..${END_TID} k_packed=${K_PACKED} py=${PACK_PY} gpus=${CUDA_VISIBLE_DEVICES:-unset}"
nvidia-smi --query-gpu=index,name,driver_version,memory.free --format=csv,noheader || true

declare -a PIDS=()
declare -a TIDS=()

for OFFSET in 0 1 2 3; do
  TID=$(( START_TID + OFFSET ))
  TIDS+=("$TID")
  (
    WORKER_TMP="${PACK_TMP}/task_${TID}"
    mkdir -p "$WORKER_TMP"
    export TMPDIR="$WORKER_TMP"
    export TMP="$WORKER_TMP"
    export TEMP="$WORKER_TMP"
    export PATH="$(dirname "$PACK_PY"):${PATH}"
    export PYTHONPATH="$(dirname "$CSBRT_DIR"):${CSBRT_DIR}:${WORK_ROOT}/cluster:${PYTHONPATH:-}"

    OUT_RECEIPT=$(printf "%s/data/receipts/task_%02d.receipt.json" "$WORK_ROOT" "$TID")
    WORKER_LOG=$(printf "%s/logs/worker_task_%02d.log" "$WORK_ROOT" "$TID")

    if [[ -f "$OUT_RECEIPT" ]]; then
      if "$PACK_PY" "$CHECK_SCRIPT" \
          --glob "$OUT_RECEIPT" \
          --min-count 1 \
          --tasks-tsv "$TASKS_TSV" \
          --only-task-id "$TID" \
          --verify-run-dir >/dev/null 2>&1; then
        echo "Idempotent skip: task ${TID} already completed and verified at ${OUT_RECEIPT}" | tee -a "$WORKER_LOG"
        exit 0
      fi
    fi

    sleep $(( OFFSET * 2 ))

    "$PACK_PY" -u "$RUN_SCRIPT" \
      --task-id "$TID" \
      --tasks-tsv "$TASKS_TSV" \
      --work-root "$WORK_ROOT" \
      --csbrt-dir "$CSBRT_DIR" \
      --out-receipt "$OUT_RECEIPT" \
      --platform cuda \
      --gres-gpu "$GRES_GPU" \
      --k-packed "$K_PACKED" \
      --cpus-requested "${SLURM_CPUS_PER_TASK:-4}" >>"$WORKER_LOG" 2>&1

    RC=$?
    if (( RC != 0 )); then
      echo "ERROR: run_bulk_engine_ka_task.py failed on task ${TID} (rc=${RC}); tail of ${WORKER_LOG}:" >&2
      tail -n 40 "$WORKER_LOG" >&2 || true
      exit "$RC"
    fi

    "$PACK_PY" "$CHECK_SCRIPT" \
      --glob "$OUT_RECEIPT" \
      --min-count 1 \
      --tasks-tsv "$TASKS_TSV" \
      --only-task-id "$TID" \
      --verify-run-dir >>"$WORKER_LOG" 2>&1
  ) &
  PIDS+=("$!")
done

FAIL_COUNT=0
for IDX in "${!PIDS[@]}"; do
  PID="${PIDS[$IDX]}"
  TID="${TIDS[$IDX]}"
  if ! wait "$PID"; then
    echo "ERROR: Packed worker for task ${TID} (pid=${PID}) exited non-zero." >&2
    FAIL_COUNT=$(( FAIL_COUNT + 1 ))
  fi
done

if (( FAIL_COUNT > 0 )); then
  echo "FAIL: ${FAIL_COUNT} of ${K_PACKED} packed workers failed in pack ${PACK_ID}." >&2
  exit 1
fi

echo "OK: All ${K_PACKED} packed tasks (${START_TID}..${END_TID}) in pack ${PACK_ID} passed content verification."
exit 0
