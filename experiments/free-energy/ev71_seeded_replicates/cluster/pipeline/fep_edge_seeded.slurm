#!/bin/bash
# One complete SEEDED FEP edge on one GPU: prepare -> bound leg -> free leg -> analyse.
#
# A copy of /work/ben/fep_ab/scripts/fep_edge.slurm (sha256 eab52d5a...) for
# ev71_seeded_replicates, with three changes and nothing else:
#   1. the manifest row is EDGE_INDEX, set by seeded_fep.sbatch, not the array
#      task id, because one array task here is one (edge, replicate);
#   2. both legs pass --seed and --seed-shim, which run_fep_leg.py applies through
#      the sitecustomize and reads back into seed_ledger.jsonl;
#   3. FEP_GCMC has no default; an unset value is refused, not taken as off.
# Executed by seeded_fep.sbatch, never submitted directly.
set -eo pipefail
: "${PIPELINE_DIR:?}" "${FEP_MANIFEST:?}" "${FEP_ROOT:?}" "${FEP_CONFIG:?}" "${EDGE_INDEX:?}"
: "${FEP_RUN_SEED:?}" "${FEP_SEED_SHIM:?}" "${FEP_GCMC:?}"
FEP_ENV="${FEP_ENV:-automated-fep}"

line_number="$((EDGE_INDEX + 2))"
row="$(awk -F '\t' -v line="$line_number" 'NR == line {print; exit}' "$FEP_MANIFEST")"
[[ -n "$row" ]] || { echo "No manifest row for edge index $EDGE_INDEX" >&2; exit 2; }
IFS=$'\t' read -r index edge_id state_a state_b prep_a prep_b bound_prmtop bound_rst7 <<< "$row"
[[ "$index" == "$EDGE_INDEX" ]] || { echo "FEP manifest index mismatch" >&2; exit 2; }

set +u
# ACTIVATE THROUGH conda.sh, NOT `mamba shell hook`. The hook subcommand does
# not exist in this user mamba (job 78561 died on
# "invalid choice: shell"), and the FEP environment lives in the colleague
# install that owns the pipeline, so CONDA_ROOT points there and is read only.
CONDA_ROOT="${CONDA_ROOT:-/home/moshe/miniforge3}"
source "$CONDA_ROOT/etc/profile.d/conda.sh"
conda activate "$FEP_ENV"
set -u

edge_root="$FEP_ROOT/$edge_id"
echo "[fep-edge] $edge_id : $state_a -> $state_b (gcmc=$FEP_GCMC)"

# 1. Prepare the perturbable bound/free streams.
prepare_args=(--state-a-preparation "$prep_a" --state-b-preparation "$prep_b"
  --output-dir "$edge_root/setup" --edge-id "$edge_id")
if [[ -n "${bound_prmtop:-}" && -n "${bound_rst7:-}" ]]; then
  prepare_args+=(--bound-prmtop "$bound_prmtop" --bound-rst7 "$bound_rst7" --align-to-bound-pose)
fi
python -u "$PIPELINE_DIR/prepare_fep.py" "${prepare_args[@]}"

# 2. Bound leg. GCMC is off by default (waters already placed); --with-gcmc re-enables.
bound_args=(--stream "$edge_root/setup/${edge_id}_bound.bss" --config "$FEP_CONFIG"
  --output-dir "$edge_root/bound" --leg bound --platform cuda --max-gpus 1
  --seed "$FEP_RUN_SEED" --seed-shim "$FEP_SEED_SHIM")
if [[ "$FEP_GCMC" == "1" ]]; then
  bound_args+=(--gcmc-bound --gcmc-selection "${GCMC_SELECTION:-resname LIG}"
    --gcmc-radius "${GCMC_RADIUS:-10 A}" --gcmc-num-waters "${GCMC_NUM_WATERS:-45}"
    --gcmc-standard-volume "${GCMC_STANDARD_VOLUME:-30.345 A^3}"
    --gcmc-excess-chemical-potential "${GCMC_EXCESS_CHEMICAL_POTENTIAL:--6.09 kcal/mol}"
    --gcmc-bulk-sampling-probability "${GCMC_BULK_SAMPLING_PROBABILITY:-0.0}")
fi
python -u "$PIPELINE_DIR/run_fep_leg.py" "${bound_args[@]}"

# 3. Free leg (never uses GCMC).
python -u "$PIPELINE_DIR/run_fep_leg.py" --stream "$edge_root/setup/${edge_id}_free.bss" \
  --config "$FEP_CONFIG" --output-dir "$edge_root/free" --leg free --platform cuda --max-gpus 1 \
  --seed "$FEP_RUN_SEED" --seed-shim "$FEP_SEED_SHIM"

# 4. Analyse this edge (DDG_bind = DG_bound - DG_free).
export PYMBAR_DISABLE_JAX="${PYMBAR_DISABLE_JAX:-1}"
export MPLCONFIGDIR="${TMPDIR:-/tmp}/matplotlib-${SLURM_JOB_ID:-local}"
python -u "$PIPELINE_DIR/analyse_fep.py" --bound-output "$edge_root/bound" \
  --free-output "$edge_root/free" --edge-id "$edge_id" --output "$edge_root/analysis.json"
echo "[fep-edge] $edge_id COMPLETE"
