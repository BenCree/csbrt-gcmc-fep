#!/bin/bash
# Put one arm's inputs and the Loch pipeline's own scripts on thira, and record what was sent.
#
# /work IS NOT SHARED between paros and thira: /work/ben/ev71_nogcmc exists on thira and not
# here, so the inputs have to be copied rather than referenced. Nothing is computed here and
# nothing is written into the owner's csbrt-gcmc-fep repository, which is read only.
#
#   $1  arm (drop|keep)   $2  receptor pdb   $3  ligand sdf   $4  marker json to write
set -u
set -o pipefail

ARM="$1"
RECEPTOR="$2"
LIGAND="$3"
MARKER="$4"

REMOTE=thira
REMOTE_ROOT=/work/ben/h08_pocket_gcmc
PIPELINE_SRC=/home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/scripts
HERE="$(cd "$(dirname "$0")/.." && pwd)"

ssh "${REMOTE}" "mkdir -p ${REMOTE_ROOT}/scripts ${REMOTE_ROOT}/inputs/${ARM} ${REMOTE_ROOT}/logs ${REMOTE_ROOT}/cluster"

# The pipeline, read-only at the source, copied so the run records the sha256 of what it ran.
scp -q "${PIPELINE_SRC}"/prepare_ev71_system.py \
       "${PIPELINE_SRC}"/ev71_equilibrate.py \
       "${PIPELINE_SRC}"/ev71_production.py \
       "${PIPELINE_SRC}"/ev71_loch_common.py \
       "${PIPELINE_SRC}"/pipeline_utils.py \
       "${PIPELINE_SRC}"/receptor_io.py \
       "${REMOTE}:${REMOTE_ROOT}/scripts/"

scp -q "${RECEPTOR}" "${REMOTE}:${REMOTE_ROOT}/inputs/${ARM}/receptor.pdb"
scp -q "${LIGAND}"   "${REMOTE}:${REMOTE_ROOT}/inputs/${ARM}/ligand.sdf"
scp -q "${HERE}/cluster/h08_gcmc.sbatch" "${HERE}/cluster/check_h08_run.py" \
       "${REMOTE}:${REMOTE_ROOT}/cluster/"

# This experiment's own scripts that the JOB runs, and the protonation receipt the charge check
# reads. Staged here rather than copied by hand: a hand copy is how the sbatch's recorded
# sha256 went stale once already, and the charge check cannot run at all without the receipt.
scp -q "${HERE}/scripts/verify_system_charges.py" "${REMOTE}:${REMOTE_ROOT}/scripts/"
scp -q "${HERE}/data/h08_receptor_adapted_ph7p0.json" \
       "${REMOTE}:${REMOTE_ROOT}/inputs/histidine_assignment.json"

# Record the sha256 of every staged file AS IT LANDED, computed on thira, so the marker
# describes the bytes the job will read and not the bytes this machine believes it sent.
REMOTE_SUMS="$(ssh "${REMOTE}" "cd ${REMOTE_ROOT} && sha256sum inputs/${ARM}/receptor.pdb inputs/${ARM}/ligand.sdf inputs/histidine_assignment.json cluster/h08_gcmc.sbatch scripts/verify_system_charges.py scripts/ev71_equilibrate.py scripts/ev71_production.py scripts/prepare_ev71_system.py")"

LOCAL_RECEPTOR="$(sha256sum "${RECEPTOR}" | cut -d' ' -f1)"
LOCAL_LIGAND="$(sha256sum "${LIGAND}" | cut -d' ' -f1)"

{
  echo "{"
  echo "  \"arm\": \"${ARM}\","
  echo "  \"remote\": \"${REMOTE}\","
  echo "  \"remote_root\": \"${REMOTE_ROOT}\","
  echo "  \"receptor_source\": \"${RECEPTOR}\","
  echo "  \"ligand_source\": \"${LIGAND}\","
  echo "  \"receptor_sha256_local\": \"${LOCAL_RECEPTOR}\","
  echo "  \"ligand_sha256_local\": \"${LOCAL_LIGAND}\","
  echo "  \"staged_sha256_on_thira\": ["
  echo "${REMOTE_SUMS}" | awk '{printf "    {\"sha256\": \"%s\", \"path\": \"%s\"},\n", $1, $2}' | sed '$ s/,$//'
  echo "  ],"
  echo "  \"staged_at\": \"$(date -Is)\","
  echo "  \"host\": \"$(hostname)\","
  echo "  \"note\": \"File movement only. Nothing is computed here and the preparation runs on thira as the first stage of the cluster job, because antechamber, parmchk2 and tleap are in the gcmc_holo environment there and in no environment on paros.\""
  echo "}"
} > "${MARKER}"

cat "${MARKER}"
