#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=72:00:00
set -eo pipefail
: "${PIPELINE_DIR:?}" "${FEP_ROOT:?}" "${EDGE_ID:?}" "${LEG:?}"
FEP_ENV="${FEP_ENV:-openfe2}"
set +u
eval "$("$HOME/miniforge3/bin/mamba" shell hook --shell bash)"
mamba activate "$FEP_ENV"
set -u
if [[ "$LEG" == "bound" ]]; then
  tx_file="$FEP_ROOT/$EDGE_ID/setup/complex_transformation.json"
else
  tx_file="$FEP_ROOT/$EDGE_ID/setup/solvent_transformation.json"
fi
args=(--transformation "$tx_file" --output-dir "$FEP_ROOT/$EDGE_ID/$LEG" --leg "$LEG" --platform CUDA)
if [[ -n "${FEP_SEED:-}" ]]; then
  args+=(--seed "$FEP_SEED")
fi
python -u "$PIPELINE_DIR/run_fep_leg.py" "${args[@]}"
