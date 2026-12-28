#!/usr/bin/env bash
#SBATCH --job-name=act21-qm
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --gres=gpu:1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=0-1
#SBATCH --exclude=g0,g1,m0
#SBATCH --nice=0
#SBATCH --output=/work/ben/cry1_cry2_minimax_dual_leads_spo_md/logs/qm_%A_%a.out
#SBATCH --error=/work/ben/cry1_cry2_minimax_dual_leads_spo_md/logs/qm_%A_%a.err

# Single-core GPU fair-share compliance (Rule 12): --cpus-per-task=1 --gres=gpu:1 with OMP_NUM_THREADS=1.
# Excludes g0,g1 (11 GB sm_75) and m0 (reserved for packed MD workloads).

set -euo pipefail

HostShort="$(hostname -s)"
case "${HostShort}" in
  g0|g1|m0)
    echo "ERROR: Refusing execution on excluded node ${HostShort}." >&2
    exit 2
    ;;
esac

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export HF_HUB_OFFLINE=1

WORK_ROOT="${ACT21_WORK_ROOT:-/work/ben/cry1_cry2_minimax_dual_leads_spo_md}"
VER_ROOT="${VER24_WORK_ROOT:-/work/ben/cry1_cry2_verified_structures}"
TASKS_TSV="${WORK_ROOT}/cluster/qm_mace_uma_2_tasks.tsv"
POSES_JSON="${WORK_ROOT}/data/staged_qm_minimax_8poses.json"
TID="${SLURM_ARRAY_TASK_ID:-0}"
MAX_SLICE="${MAX_SLICE:-999}"

if (( TID >= MAX_SLICE )); then
  echo "Task ${TID} >= MAX_SLICE ${MAX_SLICE}; skipping."
  exit 0
fi

TASK_TMP="${WORK_ROOT}/tmp/qm_job_${SLURM_ARRAY_JOB_ID:-0}_task_${TID}"
mkdir -p "${TASK_TMP}" "${WORK_ROOT}/cuda_cache/qm_${TID}" "${WORK_ROOT}/openmm_cache/qm_${TID}" "${WORK_ROOT}/logs" "${WORK_ROOT}/receipts_qm"
trap 'rm -rf "${TASK_TMP}"' EXIT
export TMPDIR="${TASK_TMP}"
export TMP="${TASK_TMP}"
export TEMP="${TASK_TMP}"
export CUDA_CACHE_PATH="${WORK_ROOT}/cuda_cache/qm_${TID}"
export OPENMM_CACHE_DIR="${WORK_ROOT}/openmm_cache/qm_${TID}"

ROW=$(awk -F'\t' -v tid="${TID}" 'NR>1 && $1==tid {gsub(/\r/, ""); print; exit}' "${TASKS_TSV}")
if [[ -z "${ROW}" ]]; then
  echo "ERROR: No row for task_id=${TID} in ${TASKS_TSV}" >&2
  exit 2
fi

KIND=$(echo "${ROW}" | cut -f2)
OUT_RECEIPT=$(printf "%s/receipts_qm/qm_task_%02d.result.json" "${WORK_ROOT}" "${TID}")
WORKER_LOG="${WORK_ROOT}/logs/qm_worker_task_${TID}.log"

case "${KIND}" in
  qm_mace_polar)
    PY_BIN="/home/ben/miniforge3/envs/al_mace/bin/python"
    ;;
  qm_uma)
    PY_BIN="/home/ben/miniforge3/envs/uma-openmm/bin/python"
    ;;
  *)
    echo "ERROR: Unsupported QM kind ${KIND}" >&2
    exit 2
    ;;
esac

export PATH="$(dirname "${PY_BIN}"):${PATH}"

{
  echo "host=${HostShort} task_id=${TID} kind=${KIND} py=${PY_BIN} gpus=${CUDA_VISIBLE_DEVICES:-unset}"
  nvidia-smi --query-gpu=index,name,driver_version,memory.free --format=csv,noheader || true
} > "${WORKER_LOG}" 2>&1

if [[ -s "${OUT_RECEIPT}" ]]; then
  if "${PY_BIN}" "${WORK_ROOT}/cluster/check_minimax_dual_receipts.py" \
      --mode qm --single-receipt "${OUT_RECEIPT}" --expected-task-id "${TID}" >> "${WORKER_LOG}" 2>&1; then
    echo "Idempotent skip: QM task ${TID} (${KIND}) already verified at ${OUT_RECEIPT}" | tee -a "${WORKER_LOG}"
    exit 0
  fi
fi

"${PY_BIN}" -u "${WORK_ROOT}/scripts/run_qm_minimax_batch.py" \
  --task-id "${TID}" \
  --tasks-tsv "${TASKS_TSV}" \
  --poses-json "${POSES_JSON}" \
  --verified-root "${VER_ROOT}" \
  --work-root "${WORK_ROOT}" \
  --cpus-requested 1 \
  --out-receipt "${OUT_RECEIPT}" \
  >> "${WORKER_LOG}" 2>&1

cat "${WORKER_LOG}"
