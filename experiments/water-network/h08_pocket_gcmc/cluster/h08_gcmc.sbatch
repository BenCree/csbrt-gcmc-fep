#!/bin/bash
#SBATCH --job-name=h08_gcmc
#SBATCH --partition=all
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=10:00:00
#SBATCH --output=/work/ben/h08_pocket_gcmc/logs/h08_gcmc_%A_%a.out
#SBATCH --error=/work/ben/h08_pocket_gcmc/logs/h08_gcmc_%A_%a.err
#
# One arm of the H08 pocket GCMC: preparation, Ludovic-order equilibration, production.
#
# WHICH GPUs AND WHY. `--gres=gpu:1` with no node constraint, because every card on thira is
# acceptable for THIS work and the reason differs by card. The 11 GB RTX 2080 Ti (g0, g1) are
# sm_75 and this lab's bundled gnina build has no sm_75 kernels, but that is a property of that
# build and not of the cards: OpenFE reached equilibration iteration 190 of 400 on g0 on
# 2026-11-16 with no sm_75 error. LOCH IS A THIRD CASE AND IS NOT COVERED BY EITHER: it compiles
# its own CUDA kernels at run time with nvcc (ev71_loch_common.nvcc_path), so whether it runs on
# sm_75 is a question this job answers rather than assumes, and the smoke arm is what answers
# it. On memory, this system is roughly 8,000 protein atoms plus solvent, well inside 11 GB.
#
# WHAT IS PINNED. Every executable is one absolute path. Thread counts are capped at 1 because
# the work is on the GPU and an uncapped BLAS on a 32-core node competes with every other job.
#
# ENVIRONMENT VARIABLES, all required, none defaulted:
#   ARM          drop | keep        which receptor normalisation; names the output directory
#   RECEPTOR     absolute path to the normalised receptor PDB
#   LIGAND       absolute path to the SDF CARRYING charge and multiplicity metadata
#   LIGAND_CHARGE  net formal charge, restated on the command line so the run record holds it
#   SEED         the RNG seed, recorded in every stage signature
#   CYCLES       production cycles
#   MD_STEPS     production MD steps per cycle
#   ATTEMPTS     production GCMC attempts per cycle
#   UVT1_CYCLES  equilibration-stage-1 cycles
#   UVT1_ATTEMPTS  attempts per UVT1 cycle
#   INITIAL_ATTEMPTS  GCMC attempts before the first reported UVT1 cycle
#   NPT_STEPS    NPT equilibration steps
#   UVT2_CYCLES  equilibration-stage-3 cycles
#   UVT1_REPORT_INTERVAL, NPT_REPORT_INTERVAL, UVT2_REPORT_INTERVAL,
#   PRODUCTION_REPORT_INTERVAL
#                optional, defaulting to the pipeline's own 100, 2500, 500 and 500.
#                THEY ARE NOT COSMETIC AND A REDUCED-CYCLE RUN MUST SET THEM.
#                `pipeline_utils.finite_csv` requires the CSV's step column to equal
#                `range(report_interval, total_steps + 1, report_interval)` EXACTLY, and raises
#                "No data rows" on an empty file. The canonical schedule satisfies this even
#                where the total is not a multiple of the interval: full UVT1 is 110 cycles of
#                5 steps, 550 in all, and range(100, 551, 100) is 100 to 500, which is what the
#                reporter writes. A REDUCED run does not: 5 cycles of 5 steps is 25 total, and
#                range(100, 26, 100) is empty, so the stage would die in the audit for a reason
#                that has nothing to do with what the run was testing. Set the intervals to
#                divide the reduced totals.
#   STOP_AFTER   `prepare` runs only the preparation and exits; anything else runs everything.
#                The preparation is antechamber, parmchk2 and tleap and uses NO GPU, so it can
#                be submitted on its own to idle CPU while every card on the cluster is held,
#                and it is the stage most likely to fail on a receptor this pipeline has never
#                seen. Its checkpoint is reused by the full run, so nothing is done twice.
set -u
set -o pipefail
# NOT `set -e`: a stage that fails must still write its log and leave the earlier stages'
# outputs in place, so the acceptance check can say which stage failed and the other arm is
# unaffected. Each stage is tested explicitly below.

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

#: Preparation: antechamber, parmchk2 and tleap on PATH, with rdkit and parmed. Pinned.
PREP_PY=/home/ben/miniforge3/envs/gcmc_holo/bin/python
PREP_BIN=/home/ben/miniforge3/envs/gcmc_holo/bin
#: Loch: loch 2025.2.0, sire 2025.3.0, openmm 8.4, cuda-nvcc 12.9.86 added 2026-11-16 because
#: ev71_loch_common.nvcc_path() requires an nvcc beside the interpreter and there was none.
LOCH_PY=/home/ben/miniforge3/envs/loch-gcmc/bin/python
PIPELINE=/work/ben/h08_pocket_gcmc/scripts
WORK=/work/ben/h08_pocket_gcmc/runs/${ARM}

mkdir -p "${WORK}" /work/ben/h08_pocket_gcmc/logs

echo "=== h08_gcmc arm=${ARM} job=${SLURM_JOB_ID:-local} node=$(hostname) ==="
echo "receptor=${RECEPTOR}"
echo "ligand=${LIGAND} charge=${LIGAND_CHARGE}"
echo "seed=${SEED}"
nvidia-smi --query-gpu=name,memory.total,compute_cap --format=csv,noheader
echo "--- software versions, for the run receipt ---"
"${LOCH_PY}" -I -c 'import loch, sire, openmm; print("loch", loch.__version__); print("sire", sire.__version__); print("openmm", openmm.__version__)'
"${PREP_BIN}/antechamber" -h 2>&1 | head -2
echo "=== end of receipt ==="

# ------------------------------------------------------------------ 1. preparation
if [ -f "${WORK}/prepared/preparation.complete.json" ]; then
  echo "STAGE prepare: checkpoint present, skipping"
else
  echo "STAGE prepare: starting $(date -Is)"
  # NOT `-I`. The pipeline's scripts import their siblings by bare name
  # (`from pipeline_utils import ...`), and isolated mode drops the script's own directory from
  # sys.path and ignores PYTHONPATH, so every one of them raises ModuleNotFoundError at import.
  # Jobs 110431 and 110432 failed that way in 4 seconds on 2026-11-16, which is what the
  # preparation-only run was submitted to find out. These are the project owner's own scripts,
  # staged from his repository by sha256, not downloaded code.
  PATH="${PREP_BIN}:${PATH}" "${PREP_PY}" "${PIPELINE}/prepare_ev71_system.py" \
    --receptor "${RECEPTOR}" \
    --ligand "${LIGAND}" \
    --ligand-charge "${LIGAND_CHARGE}" \
    --output-dir "${WORK}/prepared" \
    --prefix h08 2>&1 | tee "${WORK}/prepare.stdout.log"
  echo "STAGE prepare: exit=${PIPESTATUS[0]} $(date -Is)"
fi
# prepare_ev71_system.py names its solvated complex `{prefix}_solvated` (line 568), not
# `{prefix}`. Reading the name off the script rather than guessing it is the difference
# between a missing-file error here and a stage that silently runs on the wrong topology.
if [ ! -f "${WORK}/prepared/h08_solvated.prmtop" ]; then
  echo "FAILED: preparation produced no h08_solvated.prmtop; the later stages cannot run"
  exit 11
fi
# ---------------------------------------------- 1b. VERIFY, DO NOT ASSUME
#
# Read per-residue charge back out of the BUILT system's NonbondedForce rather than trusting
# the residue names in the file. Three steps wrote names on the way here (PROPKA, the CYS363
# fix, the histidine adapter) and `normalize_receptor` rewrote them again; all four could agree
# about a name and still produce a system parameterised as something else. This is the check
# that caught CYS363 in the RBFE work, and it is the one that would catch a histidine named HID
# and built as HIP.
echo "STAGE verify_charges: starting $(date -Is)"
# `--assignment` IS NOT OPTIONAL HERE. Without it the check compares each histidine against the
# nominal charge of the name in the TOPOLOGY, and tleap labels every one of them `HIS`, so the
# single intended HIP reads as a disagreement and this stage exits 13 before any GPU work. That
# false failure was seen on 2026-11-16 running the script by hand.
"${LOCH_PY}" "${PIPELINE}/verify_system_charges.py" \
  --prmtop "${WORK}/prepared/h08_solvated.prmtop" \
  --rst7 "${WORK}/prepared/h08_solvated.rst7" \
  --arm "${ARM}" \
  --expected-histidine-charge "${EXPECTED_HISTIDINE_CHARGE}" \
  --assignment "${HISTIDINE_ASSIGNMENT}" \
  --report "${WORK}/prepared/system_charges.json" 2>&1 | tee "${WORK}/verify_charges.stdout.log"
VERIFY_RC=${PIPESTATUS[0]}
echo "STAGE verify_charges: exit=${VERIFY_RC} $(date -Is)"
if [ "${VERIFY_RC}" -ne 0 ]; then
  echo "FAILED: the built system's charges do not match the protonation receipt; see ${WORK}/prepared/system_charges.json"
  exit 13
fi

if [ "${STOP_AFTER:-}" = "prepare" ]; then
  echo "STOP_AFTER=prepare: preparation and charge verification complete, exiting before the GPU stages"
  echo "=== h08_gcmc arm=${ARM} finished $(date -Is) ==="
  exit 0
fi

# ------------------------------------------------------------------ 2. equilibration
#
# UVT1 IS RUN WITH --initial-attempts 0 AND THE ATTEMPTS MOVED INTO THE CYCLES. This is a
# DELIBERATE DEVIATION from the pipeline default and it is here so a claim can be made about
# the stage. The default is UVT1_INITIAL_ATTEMPTS = 10,000 followed by 100 cycles of 1,000, and
# ev71_equilibrate.py performs that initial move BEFORE the loop and before the first
# `write_ghost_residues()` and the first `print_sampler`, so 10,000 of the 110,000 attempts
# leave no record at all. The pocket may fill inside them, which would make the equilibration
# stage look flat however badly it had drifted: the failing twin would pass by construction.
# INITIAL_ATTEMPTS=0 with UVT1_CYCLES=110 performs the same 110,000 attempts with every one of
# them inside a reported cycle. The MD differs by 50 steps, 0.1 ps, out of a stage whose whole
# MD content is 1.1 ps.
echo "STAGE equilibrate: starting $(date -Is)"
"${LOCH_PY}" "${PIPELINE}/ev71_equilibrate.py" \
  --prmtop "${WORK}/prepared/h08_solvated.prmtop" \
  --rst7 "${WORK}/prepared/h08_solvated.rst7" \
  --output-dir "${WORK}/equilibration" \
  --prefix h08 \
  --seed "${SEED}" \
  --initial-attempts "${INITIAL_ATTEMPTS}" \
  --uvt1-cycles "${UVT1_CYCLES}" \
  --uvt1-attempts "${UVT1_ATTEMPTS}" \
  --npt-steps "${NPT_STEPS}" \
  --uvt2-cycles "${UVT2_CYCLES}" \
  --uvt1-report-interval "${UVT1_REPORT_INTERVAL:-100}" \
  --npt-report-interval "${NPT_REPORT_INTERVAL:-2500}" \
  --uvt2-report-interval "${UVT2_REPORT_INTERVAL:-500}" 2>&1 | tee "${WORK}/equilibration.stdout.log"
echo "STAGE equilibrate: exit=${PIPESTATUS[0]} $(date -Is)"
if [ ! -f "${WORK}/equilibration/uvt2.complete.json" ]; then
  echo "FAILED: equilibration did not complete all three stages"
  exit 12
fi

# ------------------------------------------------------------------ 3. production
#
# THE PRODUCTION SEED IS SEED + 3, NOT SEED. `ev71_production.py` defaults its `--seed` to
# `SEED + 3` while `ev71_equilibrate.py` defaults to `SEED` and derives `SEED + 1` for NPT, so
# the pipeline gives each stage a distinct stream. Passing one number to both would have made
# UVT1 and production share a seed, which is a deviation nobody declared; the offset is
# reproduced here so the only difference from the pipeline is the one deviation that is
# written down, the UVT1 initial attempts.
echo "STAGE production: starting $(date -Is), seed $((SEED + 3))"
"${LOCH_PY}" "${PIPELINE}/ev71_production.py" \
  --prmtop "${WORK}/equilibration/h08_uvt2.prmtop" \
  --rst7 "${WORK}/equilibration/h08_uvt2.rst7" \
  --output-dir "${WORK}/production" \
  --prefix h08 \
  --seed "$((SEED + 3))" \
  --cycles "${CYCLES}" \
  --md-steps "${MD_STEPS}" \
  --attempts "${ATTEMPTS}" \
  --report-interval "${PRODUCTION_REPORT_INTERVAL:-500}" 2>&1 | tee "${WORK}/production.stdout.log"
echo "STAGE production: exit=${PIPESTATUS[0]} $(date -Is)"

# The sampler's own per-cycle report goes to stdout and nowhere else: `print_sampler` writes
# N(t) and the accepted insertion and deletion counters there, and no file in the pipeline
# holds them. The two `tee`d logs above are the only record of them, so they are named files
# beside the run rather than a SLURM log whose name depends on the job id.
echo "=== h08_gcmc arm=${ARM} finished $(date -Is) ==="
