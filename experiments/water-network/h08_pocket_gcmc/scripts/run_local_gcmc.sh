#!/bin/bash
# One H08 arm end to end on the PAROS GPU: preparation, Ludovic-order equilibration, production.
#
# This is the local counterpart of cluster/h08_gcmc.sbatch and it runs the SAME pipeline scripts
# with the SAME numbers. It exists because the project owner's standing rule of 2026-11-16 is to
# use the paros GPU rather than queue behind other people's work on thira, and the card was at
# 0 per cent with 1.6 of 19.2 GB used.
#
# THE SCARCE RESOURCE IS SNAKEMAKE'S TO HOLD, NOT THIS SCRIPT'S. The rule declares
# `resources: gpu=1` and is run with `--resources gpu=1`, so two arms cannot share the card.
# This script therefore assumes it has the GPU and does not try to arbitrate for it.
#
# THREADS ARE CAPPED AT 1 ON PURPOSE. The box is at load average 40 from a CPU redock; the work
# here is on the GPU and an uncapped BLAS on a busy machine competes with every other process.
#
#   $1 arm   $2 receptor   $3 ligand   $4 histidine assignment json   $5 work dir
#   $6 cycles   $7 attempts   $8 uvt1 cycles   $9 uvt1 attempts   $10 seed
#   $11 charge report to write
set -u
set -o pipefail
# NOT `set -e`: a stage that fails must still leave its log and the earlier stages' checkpoints
# in place, so what failed can be read off the output. Each stage is tested explicitly.

ARM="$1"; RECEPTOR="$(readlink -f "$2")"; LIGAND="$(readlink -f "$3")"
ASSIGNMENT="$(readlink -f "$4")"; WORK="$5"
CYCLES="$6"; ATTEMPTS="$7"; UVT1_CYCLES="$8"; UVT1_ATTEMPTS="$9"; SEED="${10}"
CHARGE_REPORT="${11}"

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

#: Loch on paros, reproduced from thira's explicit pin so both machines run the same bytes.
LOCH_PY=/home/ben/miniforge3/envs/loch-gcmc/bin/python
#: Preparation: antechamber, parmchk2 and tleap with parmed and rdkit.
PREP_PY=/home/ben/miniforge3/envs/almd/bin/python
PREP_BIN=/home/ben/miniforge3/envs/almd/bin
#: The owner's pipeline, read only. Absolute, pinned, never resolved by glob.
PIPELINE=/home/ben/code/projects/free-energy/csbrt-gcmc-fep/loch_fep_pipeline/scripts
HERE="$(cd "$(dirname "$0")/.." && pwd)"

# THE ONE DELIBERATE DEVIATION, and it is the same one the sbatch makes. UVT1 runs with
# --initial-attempts 0 so every one of its attempts falls inside a reported cycle: the default
# performs 10,000 before the first `print_sampler`, and if the pocket fills inside them the
# failing twin passes by construction. The attempt total is unchanged.
INITIAL_ATTEMPTS=0

# Report intervals must divide the step totals or `pipeline_utils.finite_csv` refuses the CSV:
# it requires the step column to equal range(interval, total + 1, interval) exactly and raises
# on an empty file. 5 MD steps per UVT1 cycle, so 5 divides any cycle count.
UVT1_REPORT_INTERVAL=5
NPT_STEPS=1000000
NPT_REPORT_INTERVAL=2500
UVT2_CYCLES=125
UVT2_REPORT_INTERVAL=500
PRODUCTION_REPORT_INTERVAL=500

mkdir -p "${WORK}"

echo "=== h08 local arm=${ARM} host=$(hostname) started $(date -Is) ==="
echo "receptor=${RECEPTOR}"
echo "ligand=${LIGAND}"
echo "seed=${SEED} production seed=$((SEED + 3))"
echo "cycles=${CYCLES} attempts=${ATTEMPTS} uvt1_cycles=${UVT1_CYCLES} uvt1_attempts=${UVT1_ATTEMPTS}"
nvidia-smi --query-gpu=name,memory.total,compute_cap --format=csv,noheader
echo "--- software versions, the run receipt ---"
"${LOCH_PY}" -I -c 'import loch, sire, openmm; print("loch", loch.__version__); print("sire", sire.__version__); print("openmm", openmm.__version__)'
"${PREP_BIN}/antechamber" -h 2>&1 | head -2
echo "--- sha256 of the inputs ---"
sha256sum "${RECEPTOR}" "${LIGAND}" "${ASSIGNMENT}"
echo "=== end of receipt ==="

# ------------------------------------------------------------------ 1. preparation
if [ -f "${WORK}/prepared/preparation.complete.json" ]; then
  echo "STAGE prepare: checkpoint present, skipping"
else
  echo "STAGE prepare: starting $(date -Is)"
  # No `-I`: the pipeline's scripts import their siblings by bare name and isolated mode drops
  # the script's own directory from sys.path. These are the owner's scripts, not downloads.
  PATH="${PREP_BIN}:${PATH}" "${PREP_PY}" "${PIPELINE}/prepare_ev71_system.py" \
    --receptor "${RECEPTOR}" --ligand "${LIGAND}" --ligand-charge -1 \
    --output-dir "${WORK}/prepared" --prefix h08 2>&1 | tee "${WORK}/prepare.stdout.log"
  echo "STAGE prepare: exit=${PIPESTATUS[0]} $(date -Is)"
fi
if [ ! -f "${WORK}/prepared/h08_solvated.prmtop" ]; then
  echo "FAILED: preparation produced no h08_solvated.prmtop"
  exit 11
fi

# ------------------------------------------------ 1b. VERIFY THE CHARGES, DO NOT ASSUME THEM
# Per-residue charge read out of the BUILT system's NonbondedForce. Four steps wrote residue
# names on the way here and all four could agree about a name while the system is parameterised
# as something else. `--assignment` is required: the AMBER topology labels every histidine
# `HIS`, so without the receipt the one intended HIP reads as a disagreement.
echo "STAGE verify_charges: starting $(date -Is)"
"${LOCH_PY}" "${HERE}/scripts/verify_system_charges.py" \
  --prmtop "${WORK}/prepared/h08_solvated.prmtop" \
  --rst7 "${WORK}/prepared/h08_solvated.rst7" \
  --arm "${ARM}" --expected-histidine-charge 1 --assignment "${ASSIGNMENT}" \
  --report "${CHARGE_REPORT}" 2>&1 | tee "${WORK}/verify_charges.stdout.log"
VERIFY_RC=${PIPESTATUS[0]}
echo "STAGE verify_charges: exit=${VERIFY_RC} $(date -Is)"
if [ "${VERIFY_RC}" -ne 0 ]; then
  echo "FAILED: the built system's charges disagree with the protonation receipt; see ${CHARGE_REPORT}"
  exit 13
fi

# ------------------------------------------------------------------ 2. equilibration
echo "STAGE equilibrate: starting $(date -Is)"
"${LOCH_PY}" "${PIPELINE}/ev71_equilibrate.py" \
  --prmtop "${WORK}/prepared/h08_solvated.prmtop" \
  --rst7 "${WORK}/prepared/h08_solvated.rst7" \
  --output-dir "${WORK}/equilibration" --prefix h08 \
  --seed "${SEED}" --initial-attempts "${INITIAL_ATTEMPTS}" \
  --uvt1-cycles "${UVT1_CYCLES}" --uvt1-attempts "${UVT1_ATTEMPTS}" \
  --uvt1-report-interval "${UVT1_REPORT_INTERVAL}" \
  --npt-steps "${NPT_STEPS}" --npt-report-interval "${NPT_REPORT_INTERVAL}" \
  --uvt2-cycles "${UVT2_CYCLES}" --uvt2-report-interval "${UVT2_REPORT_INTERVAL}" \
  2>&1 | tee "${WORK}/equilibration.stdout.log"
echo "STAGE equilibrate: exit=${PIPESTATUS[0]} $(date -Is)"
if [ ! -f "${WORK}/equilibration/uvt2.complete.json" ]; then
  echo "FAILED: equilibration did not complete all three stages"
  exit 12
fi

# ------------------------------------------------------------------ 3. production
# The production seed is SEED + 3, which is the pipeline's own offset: ev71_production.py
# defaults to SEED + 3 while ev71_equilibrate.py defaults to SEED and derives SEED + 1 for NPT.
# Passing one number to both would make UVT1 and production share a stream.
echo "STAGE production: starting $(date -Is)"
"${LOCH_PY}" "${PIPELINE}/ev71_production.py" \
  --prmtop "${WORK}/equilibration/h08_uvt2.prmtop" \
  --rst7 "${WORK}/equilibration/h08_uvt2.rst7" \
  --output-dir "${WORK}/production" --prefix h08 \
  --seed "$((SEED + 3))" --cycles "${CYCLES}" --md-steps 2000 \
  --attempts "${ATTEMPTS}" --report-interval "${PRODUCTION_REPORT_INTERVAL}" \
  2>&1 | tee "${WORK}/production.stdout.log"
echo "STAGE production: exit=${PIPESTATUS[0]} $(date -Is)"

# The analysis rules read these at the top of the arm's directory, and `print_sampler`'s
# per-cycle N(t) and accepted-move counters exist in the tee'd logs and nowhere else.
for f in h08-raw.dcd h08-loch-ghosts.prmtop h08-gcmc-ghosts.txt production.complete.json; do
  if [ -f "${WORK}/production/${f}" ]; then
    ln -sf "${WORK}/production/${f}" "${WORK}/${f}"
  else
    echo "FAILED: production did not write ${f}"
    exit 14
  fi
done

echo "=== h08 local arm=${ARM} finished $(date -Is) ==="
