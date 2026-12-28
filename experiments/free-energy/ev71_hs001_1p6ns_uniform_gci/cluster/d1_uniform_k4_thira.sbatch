#!/usr/bin/env bash
#SBATCH --job-name=d1_uni_k4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=14G
#SBATCH --time=36:00:00
#SBATCH --array=0-3
#SBATCH --exclude=g0,g1
#SBATCH --nice=100
#SBATCH --partition=all
#SBATCH --output=/work/ben/ev71_hs001_1p6ns_uniform_gci/logs/d1_uni_k4_%A_%a.out
#SBATCH --error=/work/ben/ev71_hs001_1p6ns_uniform_gci/logs/d1_uni_k4_%A_%a.err

set -uo pipefail

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export PYMBAR_DISABLE_JAX=1
export HF_HUB_OFFLINE=1

K_PACKED=4
GRES_GPU=1
WORK_ROOT="${D1_WORK_ROOT:-/work/ben/ev71_hs001_1p6ns_uniform_gci}"
CSBRT_DIR="${D1_CSBRT_DIR:-${WORK_ROOT}/csbrt/src/csbrt}"
if [[ ! -d "$CSBRT_DIR" && -d "${WORK_ROOT}/csbrt/csbrt" ]]; then
  CSBRT_DIR="${WORK_ROOT}/csbrt/csbrt"
fi
TASKS_TSV="${D1_TASKS_TSV:-${WORK_ROOT}/cluster/d1_uniform_16_tasks.tsv}"
CHECK_SCRIPT="${WORK_ROOT}/cluster/check_d1_uniform_gci.py"
RUN_SCRIPT="${WORK_ROOT}/scripts/run_d1_uniform_gci_rex.py"
PACK_IDX="${SLURM_ARRAY_TASK_ID:-0}"
MAX_PACK="${MAX_PACK:-4}"

if (( PACK_IDX >= MAX_PACK )); then
  echo "Pack ${PACK_IDX} >= MAX_PACK ${MAX_PACK}; skipping."
  exit 0
fi

PACK_TMP="${WORK_ROOT}/tmp/job_${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-0}}_pack_${PACK_IDX}"
mkdir -p "$PACK_TMP" "${WORK_ROOT}/cuda_cache" "${WORK_ROOT}/openmm_cache" "${WORK_ROOT}/logs" "${WORK_ROOT}/data/receipts" "${WORK_ROOT}/runs"
trap 'rm -rf "$PACK_TMP"' EXIT
export CUDA_CACHE_PATH="${WORK_ROOT}/cuda_cache"
export OPENMM_CACHE_DIR="${WORK_ROOT}/openmm_cache"

LOCH_PY="${D1_LOCH_PY:-/home/aldo/miniforge3/envs/cry-loch-babel/bin/python}"
export PATH="$(dirname "$LOCH_PY"):${PATH}"
export PYTHONPATH="$(dirname "$CSBRT_DIR"):${CSBRT_DIR}:${PYTHONPATH:-}"

if [[ ! -f "$TASKS_TSV" ]]; then
  echo "ERROR: Missing tasks TSV at ${TASKS_TSV}" >&2
  exit 2
fi
if [[ ! -f "${CSBRT_DIR}/gci_rex.py" || ! -f "${CSBRT_DIR}/ev71_loch_common.py" ]]; then
  echo "ERROR: Missing unmodified csbrt modules under ${CSBRT_DIR}" >&2
  exit 2
fi
if [[ ! -f "${WORK_ROOT}/inputs/ev71_2a_x7259a_uvt2.prmtop" || ! -f "${WORK_ROOT}/inputs/ev71_2a_x7259a_uvt2.rst7" ]]; then
  echo "ERROR: Missing staged EV-A71 inputs under ${WORK_ROOT}/inputs/" >&2
  exit 2
fi

START_TID=$(( PACK_IDX * K_PACKED ))
END_TID=$(( START_TID + K_PACKED - 1 ))
echo "host=$(hostname) pack=${PACK_IDX} tasks=${START_TID}..${END_TID} k_packed=${K_PACKED} py=${LOCH_PY} gpus=${CUDA_VISIBLE_DEVICES:-unset}"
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

    OUT_RECEIPT=$(printf "%s/data/receipts/task_%02d.receipt.json" "$WORK_ROOT" "$TID")
    WORKER_LOG=$(printf "%s/logs/worker_task_%02d.log" "$WORK_ROOT" "$TID")
    printf "STARTING task=%02d pack=%d host=%s utc=%s\n" "$TID" "$PACK_IDX" "$(hostname)" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >>"$WORKER_LOG"

    if [[ -f "$OUT_RECEIPT" ]]; then
      if "$LOCH_PY" "$CHECK_SCRIPT" \
          --glob "$OUT_RECEIPT" \
          --min-count 1 \
          --tasks-tsv "$TASKS_TSV" \
          --only-task-id "$TID" \
          --verify-run-dir >/dev/null 2>&1; then
        echo "Idempotent skip: task ${TID} already completed and verified at ${OUT_RECEIPT}" | tee -a "$WORKER_LOG"
        exit 0
      fi
    fi

    sleep $(( OFFSET * 5 ))

    "$LOCH_PY" -u "$RUN_SCRIPT" \
      --task-id "$TID" \
      --tasks-tsv "$TASKS_TSV" \
      --csbrt-dir "$CSBRT_DIR" \
      --out-receipt "$OUT_RECEIPT" \
      --gres-gpu "$GRES_GPU" \
      --k-packed "$K_PACKED" \
      --max-active-contexts 2 \
      --dcd-stride 0 \
      --pressure-stride 2 >>"$WORKER_LOG" 2>&1

    RC=$?
    if (( RC != 0 )); then
      echo "ERROR: run_d1_uniform_gci_rex.py failed on task ${TID} (rc=${RC}); tail of ${WORKER_LOG}:" >&2
      tail -n 40 "$WORKER_LOG" >&2 || true
      exit "$RC"
    fi

    "$LOCH_PY" "$CHECK_SCRIPT" \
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
  echo "FAIL: ${FAIL_COUNT} of ${K_PACKED} packed workers failed in pack ${PACK_IDX}." >&2
  exit 1
fi

echo "OK: All ${K_PACKED} packed tasks (${START_TID}..${END_TID}) in pack ${PACK_IDX} passed content verification."
exit 0
