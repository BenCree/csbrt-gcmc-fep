#!/usr/bin/env bash
#SBATCH --job-name=act21-md-k6
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --gres=gpu:1
#SBATCH --mem=14G
#SBATCH --time=12:00:00
#SBATCH --array=0-0
#SBATCH --nodelist=j0,j1
#SBATCH --nice=50
#SBATCH --output=/work/ben/cry1_cry2_minimax_dual_leads_spo_md/logs/arm_b_%A_%a.out
#SBATCH --error=/work/ben/cry1_cry2_minimax_dual_leads_spo_md/logs/arm_b_%A_%a.err

# Off-hours RTX 4090 targeting (Standing Rule 10) + fair-share K=6 multi-task GPU packing (Standing Rule 13):
# Packs all 6 single-thread 25.00 ns explicit-water CUDA PME MD tasks onto 1 RTX 4090 GPU (--cpus-per-task=6 --gres=gpu:1).

set -euo pipefail

HostShort="$(hostname -s)"
case "${HostShort}" in
  g0|g1)
    echo "ERROR: Refusing execution on excluded sm_75 node ${HostShort}." >&2
    exit 2
    ;;
esac

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

if [[ -x "/home/aldo/miniforge3/envs/cry-loch-babel/bin/python" ]]; then
  PY_EXE="/home/aldo/miniforge3/envs/cry-loch-babel/bin/python"
elif [[ -x "/home/ben/miniforge3/envs/loch-cuda124/bin/python" ]]; then
  PY_EXE="/home/ben/miniforge3/envs/loch-cuda124/bin/python"
else
  echo "ERROR: Missing OpenMM CUDA Python environment on ${HostShort}" >&2
  exit 127
fi

WORK_ROOT="${ACT21_WORK_ROOT:-/work/ben/cry1_cry2_minimax_dual_leads_spo_md}"
K_PACK=6
MAX_SLICE="${MAX_SLICE:-6}"

ulimit -Sn 65536 2>/dev/null || true
mkdir -p "${WORK_ROOT}/logs" "${WORK_ROOT}/runs_arm_b" "${WORK_ROOT}/receipts_arm_b" "${WORK_ROOT}/cuda_cache" "${WORK_ROOT}/openmm_cache" "${WORK_ROOT}/tmp"

echo "host=${HostShort} starting Arm B K=${K_PACK} 25.0 ns PME MD pack"
nvidia-smi --query-gpu=index,name,memory.free --format=csv,noheader || true

PIDS=()
for (( TID=0; TID<K_PACK; TID++ )); do
  if (( TID >= MAX_SLICE )); then
    continue
  fi
  WTMP="${WORK_ROOT}/tmp/armb_${SLURM_ARRAY_JOB_ID:-0}_task_${TID}"
  mkdir -p "${WTMP}" "${WORK_ROOT}/cuda_cache/b_${TID}" "${WORK_ROOT}/openmm_cache/b_${TID}"
  REC_JSON=$(printf "%s/receipts_arm_b/task_%02d.result.json" "${WORK_ROOT}" "${TID}")
  WLOG="${WORK_ROOT}/logs/arm_b_worker_task_${TID}.log"
  (
    trap 'rm -rf "${WTMP}"' EXIT
    export TMPDIR="${WTMP}" TMP="${WTMP}" TEMP="${WTMP}"
    export CUDA_CACHE_PATH="${WORK_ROOT}/cuda_cache/b_${TID}"
    export OPENMM_CACHE_DIR="${WORK_ROOT}/openmm_cache/b_${TID}"
    echo "Starting Arm B 25.0 ns worker task_id=${TID} on host=${HostShort}" > "${WLOG}"
    if [[ -s "${REC_JSON}" ]]; then
      if "${PY_EXE}" "${WORK_ROOT}/cluster/check_minimax_dual_receipts.py" \
          --mode arm_b --single-receipt "${REC_JSON}" --expected-task-id "${TID}" >> "${WLOG}" 2>&1; then
        echo "Idempotent skip: ${REC_JSON} already content-verified." >> "${WLOG}"
        exit 0
      fi
    fi
    exec "${PY_EXE}" -u "${WORK_ROOT}/scripts/run_arm_b_25ns_lemnos_md.py" \
      --task-id "${TID}" \
      --tasks-tsv "${WORK_ROOT}/cluster/arm_b_6_tasks.tsv" \
      --work-root "${WORK_ROOT}" \
      --runs-dir "${WORK_ROOT}/runs_arm_b" \
      --receipts-dir "${WORK_ROOT}/receipts_arm_b" \
      --k-packed "${K_PACK}" \
      >> "${WLOG}" 2>&1
  ) &
  PIDS+=("$!")
done

FAIL_COUNT=0
for pid in "${PIDS[@]}"; do
  if ! wait "${pid}"; then
    FAIL_COUNT=$(( FAIL_COUNT + 1 ))
  fi
done

if [[ "${FAIL_COUNT}" -ne 0 ]]; then
  echo "ERROR: ${FAIL_COUNT} of ${#PIDS[@]} packed Arm B workers failed." >&2
  exit 1
fi

"${PY_EXE}" "${WORK_ROOT}/cluster/check_minimax_dual_receipts.py" \
  --mode arm_b --receipts-dir "${WORK_ROOT}/receipts_arm_b" --expected-count 6
echo "OK: all 6 packed 25.0 ns Arm B workers completed and verified."
