#!/bin/bash
#SBATCH --job-name=ev71seed
#SBATCH --output=/work/ben/ev71_seeded_replicates/logs/%x_%A_%a.out
#SBATCH --error=/work/ben/ev71_seeded_replicates/logs/%x_%A_%a.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#
# EV-A71 2A relative FEP, one (edge, replicate) per array task, each replicate
# with a recorded random seed and its own independent GCMC production frame.
#
# WHAT IT DECIDES. The completed campaign (moshe@thira:/home/moshe/cry/project_2,
# fep-runs-rep{1,2,3}) started all three replicates of every edge from one bound
# frame, so its between-replicate scatter is seed noise at fixed water. Here
# replicate r of an edge starts from the final frame of a DIFFERENT density-series
# GCMC run of ligand state_a, so the spread includes water placement.
#
# PROTOCOL. Identical to the completed campaign except for the seed and the frame:
# same pipeline sources (copied from /work/ben/fep_ab/scripts, whose Python files
# are byte-identical to /home/moshe/cry/project_2/scripts), same SOMD2 config
# (sha256 pinned below, the 5 ns file the campaign ran), same rep1 preparations,
# bound-leg GCMC off. The seed is applied through cluster/shim/sitecustomize.py
# because SOMD2 2026.1.0 has no seed option.
#
# GPU CHOICE. Constrained to k1,k2 (RTX 4000 Ada, sm_89) by the caller. The g
# nodes are excluded because their sm_75 cards cannot run every CUDA build in
# this lab (LAB.md), and the others were held by other users when submitted.
#
# ONE TASK = ROW t+1 OF replicates.tsv (header is row 1). Submitted as
#   sbatch --array=<task ids> seeded_fep.sbatch
# A task whose seed, frame rule or frame digest is missing, or whose frame or
# config does not match the pinned digest, exits 2 before any GPU work.
set -euo pipefail

ROOT=/work/ben/ev71_seeded_replicates
#: sha256 of /home/moshe/cry/project_2/scripts/somd2_config.yaml, the 5 ns config
#: every fep-runs-rep{1,2,3} bound leg records in signature.config_sha256.
CONFIG_SHA=c343872cd79df10bf25a4b1551c2618011f76777247b62bdfcde2cf14443360e
export FEP_CONFIG="$ROOT/configs/somd2_config.yaml"
export PIPELINE_DIR="$ROOT/scripts"
export FEP_SEED_SHIM="$ROOT/shim"
export FEP_ENV=automated-fep
export FEP_GCMC=0
REPLICATES="$ROOT/manifests/replicates.tsv"
: "${SLURM_ARRAY_TASK_ID:?submit as an array; one task is one (edge, replicate)}"

refuse() { echo "REFUSED: $*" >&2; exit 2; }

[ -f "$REPLICATES" ] || refuse "no replicate table at $REPLICATES"
# SLICE GATE. With SLICE_GATE_TASKS set (e.g. 0,1,2), a task refuses to start
# unless the acceptance check passes on those validation tasks. Submitted with
# --dependency=afterany on the slice, so no GPU work starts before the slice is
# accepted by its content, not merely by its exit code.
if [ -n "${SLICE_GATE_TASKS:-}" ]; then
  python3 "$ROOT/check_seeded_run.py" --root "$ROOT" --tasks "$SLICE_GATE_TASKS" \
    || refuse "validation slice tasks $SLICE_GATE_TASKS are not accepted"
fi
row="$(awk -F '\t' -v t="$SLURM_ARRAY_TASK_ID" 'NR > 1 && $1 == t {print; exit}' "$REPLICATES")"
[ -n "$row" ] || refuse "no row for task $SLURM_ARRAY_TASK_ID in $REPLICATES"
IFS=$'\t' read -r task edge_index edge_id replicate run_seed state_a frame_rule \
  frame_density_rep frame_gcmc_seed bound_prmtop bound_rst7 bound_rst7_sha256 manifest \
  <<< "$row"

[ -n "$run_seed" ] && [ "$run_seed" -ge 1 ] || refuse "task $task has no run seed"
[ -n "$frame_rule" ] || refuse "task $task has no frame selection rule"
[ -n "$frame_density_rep" ] || refuse "task $task names no density-series replicate"
[ -n "$bound_rst7_sha256" ] || refuse "task $task has no frame digest"
[ -f "$manifest" ] || refuse "manifest $manifest missing"

got_config="$(sha256sum "$FEP_CONFIG" | cut -d' ' -f1)"
[ "$got_config" == "$CONFIG_SHA" ] || refuse "config digest $got_config is not the pinned $CONFIG_SHA"
got_frame="$(sha256sum "$bound_rst7" | cut -d' ' -f1)"
[ "$got_frame" == "$bound_rst7_sha256" ] || refuse "frame $bound_rst7 digest $got_frame differs from the table"
# The manifest row the edge script will read must name the same frame.
mrow="$(awk -F '\t' -v line="$((edge_index + 2))" 'NR == line {print; exit}' "$manifest")"
[ "$(echo "$mrow" | cut -f8)" == "$bound_rst7" ] || refuse "manifest row $edge_index does not name $bound_rst7"

export FEP_MANIFEST="$manifest"
export FEP_ROOT="$ROOT/runs/rep${replicate}"
export EDGE_INDEX="$edge_index"
export FEP_RUN_SEED="$run_seed"
edge_root="$FEP_ROOT/$edge_id"
mkdir -p "$edge_root"

# The receipt is written BEFORE the work, so an interrupted run is identifiable
# and the acceptance check can refuse a run that lacks it.
cat > "$edge_root/receipt.json" <<JSON
{"experiment": "ev71_seeded_replicates", "task": $task, "edge_index": $edge_index,
 "edge_id": "$edge_id", "replicate": $replicate, "run_seed": $run_seed,
 "seed_applied_by": "$FEP_SEED_SHIM/sitecustomize.py",
 "seed_shim_sha256": "$(sha256sum "$FEP_SEED_SHIM/sitecustomize.py" | cut -d' ' -f1)",
 "state_a": "$state_a", "frame_rule": "$frame_rule",
 "frame_density_rep": "$frame_density_rep", "frame_gcmc_seed": "$frame_gcmc_seed",
 "bound_prmtop": "$bound_prmtop", "bound_rst7": "$bound_rst7",
 "bound_rst7_sha256": "$bound_rst7_sha256",
 "config": "$FEP_CONFIG", "config_sha256": "$got_config", "fep_gcmc": $FEP_GCMC,
 "manifest": "$manifest",
 "run_fep_leg_sha256": "$(sha256sum "$PIPELINE_DIR/run_fep_leg.py" | cut -d' ' -f1)",
 "job": "${SLURM_ARRAY_JOB_ID:-none}", "array_task": "${SLURM_ARRAY_TASK_ID}",
 "host": "$(hostname)", "started": "$(date -Is)"}
JSON

export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
echo "[ev71seed] task=$task edge=$edge_id rep=$replicate seed=$run_seed frame=$frame_density_rep"
# The task's exit status is recorded, so a run that dies has a row in the tables
# and is refused there, rather than silently having none.
set +e
bash "$PIPELINE_DIR/fep_edge_seeded.slurm"
rc=$?
echo "{\"exit\": $rc, \"ended\": \"$(date -Is)\", \"job\": \"${SLURM_ARRAY_JOB_ID:-none}\"}" \
  > "$edge_root/ended.json"
exit $rc
