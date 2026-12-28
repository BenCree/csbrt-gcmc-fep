#!/usr/bin/env bash
#SBATCH --job-name=act21-spo-k6
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --gres=gpu:1
#SBATCH --mem=14G
#SBATCH --time=24:00:00
#SBATCH --array=0-0
#SBATCH --exclude=g0,g1
#SBATCH --nice=0
#SBATCH --output=/work/ben/cry1_cry2_minimax_dual_leads_spo_md/logs/arm_a_%A_%a.out
#SBATCH --error=/work/ben/cry1_cry2_minimax_dual_leads_spo_md/logs/arm_a_%A_%a.err

# Fair-share multi-task GPU packing (Rule 12): packs K=6 single-thread 1-core 27.5 ns SPO-GCMC+MD
# tasks onto 1 GPU (--cpus-per-task=6 --gres=gpu:1 --mem=14G). Post-t0 DCD analysis streams via
# md.iterload(..., chunk=250) so 6 concurrent workers stay well under 14G host RAM.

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
  echo "ERROR: Missing CUDA Loch Python environment on ${HostShort}" >&2
  exit 127
fi

WORK_ROOT="${ACT21_WORK_ROOT:-/work/ben/cry1_cry2_minimax_dual_leads_spo_md}"
VER_ROOT="${VER24_WORK_ROOT:-/work/ben/cry1_cry2_verified_structures}"
K_PACK=6
PACK_ID="${SLURM_ARRAY_TASK_ID:-0}"
START_TID=$(( PACK_ID * K_PACK ))
MAX_SLICE="${MAX_SLICE:-6}"

ulimit -Sn 65536 2>/dev/null || true
mkdir -p "${WORK_ROOT}/logs" "${WORK_ROOT}/runs_arm_a" "${WORK_ROOT}/receipts_arm_a" "${WORK_ROOT}/cuda_cache" "${WORK_ROOT}/openmm_cache" "${WORK_ROOT}/tmp"
export PATH="$(dirname "${PY_EXE}"):${PATH}"
export PYTHONPATH="${WORK_ROOT}/csbrt_src:${WORK_ROOT}/csbrt_src/csbrt"

echo "host=${HostShort} pack_id=${PACK_ID} k_pack=${K_PACK} tasks=${START_TID}..$(( START_TID + K_PACK - 1 ))"
nvidia-smi --query-gpu=index,name,memory.free --format=csv,noheader || true

PIDS=()
for (( w=0; w<K_PACK; w++ )); do
  TID=$(( START_TID + w ))
  if (( TID >= MAX_SLICE )); then
    continue
  fi
  WTMP="${WORK_ROOT}/tmp/job_${SLURM_ARRAY_JOB_ID:-0}_task_${TID}"
  mkdir -p "${WTMP}" "${WORK_ROOT}/cuda_cache/t_${TID}" "${WORK_ROOT}/openmm_cache/t_${TID}"
  REC_JSON=$(printf "%s/receipts_arm_a/task_%02d.result.json" "${WORK_ROOT}" "${TID}")
  WLOG="${WORK_ROOT}/logs/arm_a_worker_task_${TID}.log"
  (
    trap 'rm -rf "${WTMP}"' EXIT
    export TMPDIR="${WTMP}" TMP="${WTMP}" TEMP="${WTMP}"
    export CUDA_CACHE_PATH="${WORK_ROOT}/cuda_cache/t_${TID}"
    export OPENMM_CACHE_DIR="${WORK_ROOT}/openmm_cache/t_${TID}"
    echo "Starting Arm A 27.5 ns worker task_id=${TID} on host=${HostShort}" > "${WLOG}"
    if [[ -s "${REC_JSON}" ]]; then
      if "${PY_EXE}" "${WORK_ROOT}/cluster/check_minimax_dual_receipts.py" \
          --mode arm_a --single-receipt "${REC_JSON}" --expected-task-id "${TID}" >> "${WLOG}" 2>&1; then
        echo "Idempotent skip: ${REC_JSON} already content-verified." >> "${WLOG}"
        exit 0
      fi
    fi
    exec "${PY_EXE}" -u "${WORK_ROOT}/scripts/run_arm_a_27p5ns_spo_task.py" \
      --task-id "${TID}" \
      --tasks-tsv "${WORK_ROOT}/cluster/arm_a_6_tasks.tsv" \
      --verified-root "${VER_ROOT}" \
      --work-root "${WORK_ROOT}" \
      --k-packed "${K_PACK}" \
      --cpus-requested "${K_PACK}" \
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
  echo "ERROR: ${FAIL_COUNT} of ${#PIDS[@]} packed Arm A workers failed in pack ${PACK_ID}." >&2
  exit 1
fi
echo "OK: all ${#PIDS[@]} packed 27.5 ns Arm A workers completed in pack ${PACK_ID}."
