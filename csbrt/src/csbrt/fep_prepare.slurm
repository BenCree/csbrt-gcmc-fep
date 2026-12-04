#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
set -eo pipefail
: "${PIPELINE_DIR:?}" "${FEP_MANIFEST:?}" "${FEP_ROOT:?}" "${FEP_EDGE_INDEX:?}"
FEP_ENV="${FEP_ENV:-openfe2}"
FEP_CONFIG="${FEP_CONFIG:-$PIPELINE_DIR/openfe_settings.yaml}"
row="$(awk -F '\t' -v line="$((FEP_EDGE_INDEX + 2))" 'NR == line {print; exit}' "$FEP_MANIFEST")"
IFS=$'\t' read -r index edge_id state_a state_b prep_a prep_b bound_prmtop bound_rst7 <<< "$row"
[[ "$index" == "$FEP_EDGE_INDEX" ]] || { echo "FEP manifest index mismatch" >&2; exit 2; }
set +u
eval "$("$HOME/miniforge3/bin/mamba" shell hook --shell bash)"
mamba activate "$FEP_ENV"
set -u
water_mode="${FEP_WATER_MODE:-}"
if [[ -z "$water_mode" ]]; then
  if [[ -n "${bound_prmtop:-}" && -n "${bound_rst7:-}" ]]; then
    water_mode="gcmc_seeded"
  else
    water_mode="crystal_retained"
  fi
fi
prepare_args=(--state-a-preparation "$prep_a" --state-b-preparation "$prep_b"
  --water-mode "$water_mode" --settings "$FEP_CONFIG"
  --output-dir "$FEP_ROOT/$edge_id/setup" --edge-id "$edge_id")
if [[ -n "${bound_prmtop:-}" && -n "${bound_rst7:-}" ]]; then
  prepare_args+=(--bound-prmtop "$bound_prmtop" --bound-rst7 "$bound_rst7")
fi
if [[ "${FEP_ALLOW_RING_BREAKING:-1}" == "1" ]]; then
  prepare_args+=(--allow-ring-breaking)
fi
python -u "$PIPELINE_DIR/prepare_fep.py" "${prepare_args[@]}"
