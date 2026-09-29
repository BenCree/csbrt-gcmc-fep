#!/bin/bash
#SBATCH --job-name=nogcmc-smoke
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --time=01:00:00
#SBATCH --output=/work/ben/ev71_nogcmc/logs/%x-%j.out
#
# Validation of the NPT-only (no GCMC) control arm end to end on one ligand.
#
# WHY THIS EXISTS. The control arm for "do GCMC-placed waters improve RBFE
# accuracy" has never run. The previous attempt, job 68193, died in
# audit_ev71_pipeline.py, which required equilibration/uvt1.complete.json
# unconditionally; with --no-gcmc that stage never runs and never writes a
# marker. The physics path was already implemented and correct:
# ev71_equilibrate.run_npt_only and ev71_production.run_md_only both exist and
# deliberately write their handoff under the _uvt2 names so downstream stages
# need no special case. Only the auditor lacked the mode.
#
# Smoke profile: 500 NPT steps and 3 production cycles. This tests the plumbing
# and the audit, NOT the science.
set -uo pipefail
P=/work/ben/ev71_nogcmc
ENV=/home/moshe/miniforge3/envs/cry-loch-babel
PY="$ENV/bin/python"
# THE ENVIRONMENT'S bin MUST BE ON PATH. Job 77241 failed with
# "Required executable is not active: antechamber" because calling the
# interpreter by absolute path runs the right python but never prepends
# $ENV/bin, and prepare_ev71_system.py shells out to antechamber, parmchk2 and
# tleap BY NAME. Same shape as the UMA ptxas failure in al_mace.
export PATH="$ENV/bin:$PATH"
export AMBERHOME="$ENV"
mkdir -p "$P/logs" "$P/runs"
echo "node=$(hostname) gpu=${CUDA_VISIBLE_DEVICES:-none}"

"$PY" -u "$P/scripts/run_ev71_pipeline.py" \
    --project-dir "$P" \
    --receptor "$P/openbind_ev71_2a_pyrrolidine_benchmark_release/receptor/ev71_2a_x7339a_template_prepared.pdb" \
    --ligand-library "$P/openbind_ev71_2a_pyrrolidine_benchmark_release/ligands/pyrrolidine_32_rowan_docked_poses.sdf" \
    --ligand-id x7259a \
    --run-dir "$P/runs/_smoke_nogcmc/x7259a" \
    --prefix ev71_2a_x7259a \
    --seed 12345 \
    --profile smoke \
    --through production \
    --no-gcmc \
    --gcmc-platform cuda --md-platform cuda
STATUS=$?
echo "=== PIPELINE EXIT ${STATUS} ==="

echo "--- markers ---"
find "$P/runs/_smoke_nogcmc/x7259a" -name "*.complete.json" | sort
echo "--- production artifacts ---"
ls "$P/runs/_smoke_nogcmc/x7259a/production/" 2>/dev/null

# ACCEPTANCE. Both conditions, because a file that exists after a non-zero exit
# is the exact failure mode this project keeps having (ERRORS.md #285).
MARKER="$P/runs/_smoke_nogcmc/x7259a/production/production.complete.json"
if [ "$STATUS" -eq 0 ] && [ -f "$MARKER" ]; then
    echo "ACCEPT: no-GCMC control arm runs and audits end to end"
else
    echo "REJECT: exit=${STATUS}, marker=$([ -f "$MARKER" ] && echo present || echo absent)"
fi
