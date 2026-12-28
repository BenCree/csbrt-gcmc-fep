#!/usr/bin/env bash
set -euo pipefail

# Run all 6 Arm B 25.0 ns (12,500,000 steps) explicit-water CUDA PME MD tasks
# packed K=6 on lemnos NVIDIA GB10 (aarch64 sm_121) under /usr/bin/flock /home/ben/lemnos_gpu0.lock.

LOCK_FILE="${LEMNOS_GPU_LOCK:-/home/ben/lemnos_gpu0.lock}"
if [[ "${ACT21_FLOCK_HELD:-0}" != "1" ]]; then
  export ACT21_FLOCK_HELD=1
  exec /usr/bin/flock "${LOCK_FILE}" "$0" "$@"
fi

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

PY_EXE="/home/ben/miniforge3/envs/openmm-sm121/bin/python"
WORK_ROOT="${ACT21_LEMNOS_ROOT:-/tmp/ben_minimax_dual_lemnos}"
K_PACK=6
MAX_SLICE="${MAX_SLICE:-6}"

mkdir -p "${WORK_ROOT}/logs" "${WORK_ROOT}/runs_arm_b" "${WORK_ROOT}/receipts_arm_b"

echo "host=$(hostname -s) starting Arm B K=${K_PACK} 25.0 ns PME MD pack under ${LOCK_FILE}"
nvidia-smi --query-gpu=index,name,driver_version --format=csv,noheader || true

PIDS=()
for (( TID=0; TID<K_PACK; TID++ )); do
  if (( TID >= MAX_SLICE )); then
    continue
  fi
  REC_JSON=$(printf "%s/receipts_arm_b/task_%02d.result.json" "${WORK_ROOT}" "${TID}")
  WLOG="${WORK_ROOT}/logs/arm_b_worker_task_${TID}.log"
  echo "Starting Arm B 25.0 ns worker task_id=${TID} on host=$(hostname -s)" > "${WLOG}"
  if [[ -s "${REC_JSON}" ]]; then
    if "${PY_EXE}" "${WORK_ROOT}/cluster/check_minimax_dual_receipts.py" \
        --mode arm_b --single-receipt "${REC_JSON}" --expected-task-id "${TID}" >> "${WLOG}" 2>&1; then
      echo "Idempotent skip: task ${TID} already content-verified at ${REC_JSON}." >> "${WLOG}"
      continue
    fi
  fi
  "${PY_EXE}" -u "${WORK_ROOT}/scripts/run_arm_b_25ns_lemnos_md.py" \
    --task-id "${TID}" \
    --tasks-tsv "${WORK_ROOT}/cluster/arm_b_6_tasks.tsv" \
    --work-root "${WORK_ROOT}" \
    --runs-dir "${WORK_ROOT}/runs_arm_b" \
    --receipts-dir "${WORK_ROOT}/receipts_arm_b" \
    --k-packed "${K_PACK}" \
    >> "${WLOG}" 2>&1 &
  PIDS+=("$!")
done

FAIL=0
for pid in "${PIDS[@]}"; do
  if ! wait "${pid}"; then
    FAIL=$(( FAIL + 1 ))
  fi
done

if [[ "${FAIL}" -ne 0 ]]; then
  echo "ERROR: ${FAIL} of ${#PIDS[@]} Arm B 25.0 ns workers failed." >&2
  exit 1
fi

echo "OK: all 6 Arm B 25.0 ns GB10 tasks completed."
