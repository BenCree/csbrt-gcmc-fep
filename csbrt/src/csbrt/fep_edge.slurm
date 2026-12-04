#!/bin/bash
# One complete OpenFE FEP edge on one GPU: prepare -> bound leg -> free leg -> analyse.
# Submitted as a job array (one task per manifest row) by submit_fep_edges.sh.
# Each step checkpoints, so a requeued/rerun task resumes rather than restarts.
#SBATCH --job-name=fep-edge
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=72:00:00
set -eo pipefail
: "${PIPELINE_DIR:?}" "${FEP_MANIFEST:?}" "${FEP_ROOT:?}" "${FEP_CONFIG:?}" "${SLURM_ARRAY_TASK_ID:?}"
FEP_ENV="${FEP_ENV:-openfe2}"
FEP_WATER_MODE="${FEP_WATER_MODE:-}"
FEP_GCMC="${FEP_GCMC:-0}"

if [[ "$FEP_GCMC" == "1" ]]; then
  echo "FEP_GCMC=1 (gcmc_active) is not supported by OpenFE RelativeHybridTopologyProtocol; use gcmc_seeded." >&2
  exit 2
fi

line_number="$((SLURM_ARRAY_TASK_ID + 2))"
row="$(awk -F '\t' -v line="$line_number" 'NR == line {print; exit}' "$FEP_MANIFEST")"
[[ -n "$row" ]] || { echo "No manifest row for array task $SLURM_ARRAY_TASK_ID" >&2; exit 2; }
IFS=$'\t' read -r index edge_id state_a state_b prep_a prep_b bound_prmtop bound_rst7 <<< "$row"
[[ "$index" == "$SLURM_ARRAY_TASK_ID" ]] || { echo "FEP manifest index mismatch" >&2; exit 2; }

set +u
eval "$("$HOME/miniforge3/bin/mamba" shell hook --shell bash)"
mamba activate "$FEP_ENV"
set -u

water_mode="$FEP_WATER_MODE"
if [[ -z "$water_mode" ]]; then
  if [[ -n "${bound_prmtop:-}" && -n "${bound_rst7:-}" ]]; then
    water_mode="gcmc_seeded"
  else
    water_mode="crystal_retained"
  fi
fi

edge_root="$FEP_ROOT/$edge_id"
echo "[fep-edge] $edge_id : $state_a -> $state_b (water_mode=$water_mode)"

# 1. Prepare OpenFE bound/free Transformation JSONs.
prepare_args=(--state-a-preparation "$prep_a" --state-b-preparation "$prep_b"
  --water-mode "$water_mode" --settings "$FEP_CONFIG"
  --output-dir "$edge_root/setup" --edge-id "$edge_id")
if [[ -n "${bound_prmtop:-}" && -n "${bound_rst7:-}" ]]; then
  prepare_args+=(--bound-prmtop "$bound_prmtop" --bound-rst7 "$bound_rst7")
fi
if [[ "${FEP_ALLOW_RING_BREAKING:-1}" == "1" ]]; then
  prepare_args+=(--allow-ring-breaking)
fi
python -u "$PIPELINE_DIR/prepare_fep.py" "${prepare_args[@]}"

seed_args=()
if [[ -n "${FEP_SEED:-}" ]]; then
  seed_args+=(--seed "$FEP_SEED")
fi

# 2. Bound leg.
python -u "$PIPELINE_DIR/run_fep_leg.py" \
  --transformation "$edge_root/setup/complex_transformation.json" \
  --output-dir "$edge_root/bound" --leg bound --platform CUDA "${seed_args[@]}"

# 3. Free leg.
python -u "$PIPELINE_DIR/run_fep_leg.py" \
  --transformation "$edge_root/setup/solvent_transformation.json" \
  --output-dir "$edge_root/free" --leg free --platform CUDA "${seed_args[@]}"

# 4. Analyse this edge (DDG_bind = DG_bound - DG_free).
export PYMBAR_DISABLE_JAX="${PYMBAR_DISABLE_JAX:-1}"
export MPLCONFIGDIR="${TMPDIR:-/tmp}/matplotlib-${SLURM_JOB_ID:-local}"
python -u "$PIPELINE_DIR/analyse_fep.py" --bound-output "$edge_root/bound" \
  --free-output "$edge_root/free" --edge-id "$edge_id" --output "$edge_root/analysis.json"
echo "[fep-edge] $edge_id COMPLETE"
