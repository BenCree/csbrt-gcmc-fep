#!/bin/bash
#SBATCH --job-name=hsp90-of-slice
#SBATCH --output=/work/ben/hsp90_3rlp_openfe/logs/%x_%A_%a.out
#SBATCH --error=/work/ben/hsp90_3rlp_openfe/logs/%x_%A_%a.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --exclude=g0,g1,m0,h0,h1,i0,i1,j0,j1
#
# Stage-1 9-Task OpenFE RelativeHybridTopologyProtocol Validation Slice on hsp90_kung (3RLP):
#   3 archetype edges x 3 OpenFE hydration modes (unseeded_dry, crystal_retained, gcmc_seeded),
#   0.1 ns equil + 0.25 ns prod per 11 lambda windows across 8 idle GPUs on nodes k0,k1,k2,l0.
set -euo pipefail

ROOT=/work/ben/hsp90_3rlp_openfe
SCRIPTS="$ROOT/csbrt_src"
MANIFEST="$ROOT/manifests/slice_9_tasks.tsv"
PINNED_CFG_SHA="3ae28cd214e9093511c97e564e42831f72a2a1bf1edd2ae50ddde8812dbcb255"
POCKET_CENTRE="16.0847,2.5863,48.8853"

: "${SLURM_ARRAY_TASK_ID:?submit as --array=0-8%8}"

refuse() { echo "REFUSED: $*" >&2; exit 2; }

[ -f "$MANIFEST" ] || refuse "missing $MANIFEST"
row="$(awk -F '\t' -v t="$SLURM_ARRAY_TASK_ID" 'NR > 1 && $1 == t {gsub(/\r/, ""); print; exit}' "$MANIFEST")"
[ -n "$row" ] || refuse "no row for task $SLURM_ARRAY_TASK_ID in $MANIFEST"

task="$(printf '%s' "$row" | cut -f1)"
edge_index="$(printf '%s' "$row" | cut -f2)"
edge_id="$(printf '%s' "$row" | cut -f3)"
water_mode="$(printf '%s' "$row" | cut -f4)"
replicate="$(printf '%s' "$row" | cut -f5)"
run_seed="$(printf '%s' "$row" | cut -f6)"
gcmc_seed="$(printf '%s' "$row" | cut -f7)"
regime="$(printf '%s' "$row" | cut -f8)"
allow_ring_breaking="$(printf '%s' "$row" | cut -f9)"
ligand_a="$(printf '%s' "$row" | cut -f10)"
ligand_b="$(printf '%s' "$row" | cut -f11)"
state_a="$(printf '%s' "$row" | cut -f12)"
state_b="$(printf '%s' "$row" | cut -f13)"
s0_run_id="$(printf '%s' "$row" | cut -f14)"
s0_dir="$(printf '%s' "$row" | cut -f15)"
settings_path="$(printf '%s' "$row" | cut -f16)"

[ -n "$run_seed" ] && [ "$run_seed" -ge 1 ] || refuse "invalid run_seed $run_seed"
[ -f "$settings_path" ] || refuse "missing settings $settings_path"
got_cfg_sha="$(sha256sum "$settings_path" | cut -d' ' -f1)"
[ "$got_cfg_sha" = "$PINNED_CFG_SHA" ] || refuse "settings sha $got_cfg_sha != $PINNED_CFG_SHA"

RECEPTOR_PDB="$ROOT/inputs/hsp90_kung_3rlp_crystal.pdb"
GRAPHML_PATH="$ROOT/inputs/ligand_network.graphml"
[ -f "$RECEPTOR_PDB" ] || refuse "missing $RECEPTOR_PDB"
[ -f "$GRAPHML_PATH" ] || refuse "missing $GRAPHML_PATH"

if [ "$water_mode" = "gcmc_seeded" ]; then
  BOUND_PRMTOP="$s0_dir/prod/hsp90_${state_a}-production-final.prmtop"
  BOUND_RST7="$s0_dir/prod/hsp90_${state_a}-production-final.rst7"
  [ -f "$BOUND_PRMTOP" ] && [ -f "$BOUND_RST7" ] || refuse "missing S0 handoff in $s0_dir"
  FRAME_SHA="$(sha256sum "$BOUND_RST7" | cut -d' ' -f1)"
  BOUND_PRMTOP_JSON="\"$BOUND_PRMTOP\""
  BOUND_RST7_JSON="\"$BOUND_RST7\""
  FRAME_SHA_JSON="\"$FRAME_SHA\""
else
  BOUND_PRMTOP=""
  BOUND_RST7=""
  BOUND_PRMTOP_JSON="null"
  BOUND_RST7_JSON="null"
  FRAME_SHA_JSON="null"
fi

RUN_DIR="$ROOT/runs_slice/$water_mode/rep${replicate}/$edge_id"
mkdir -p "$RUN_DIR"

cat > "$RUN_DIR/receipt.json" <<JSON
{"experiment": "hsp90_3rlp_openfe",
 "task": $task,
 "edge_index": $edge_index,
 "edge_id": "$edge_id",
 "water_mode": "$water_mode",
 "regime": "$regime",
 "allow_ring_breaking": $allow_ring_breaking,
 "replicate": $replicate,
 "run_seed": $run_seed,
 "gcmc_seed": $gcmc_seed,
 "ligand_a": "$ligand_a",
 "ligand_b": "$ligand_b",
 "state_a": "$state_a",
 "state_b": "$state_b",
 "s0_run_id": "$s0_run_id",
 "bound_prmtop": $BOUND_PRMTOP_JSON,
 "bound_rst7": $BOUND_RST7_JSON,
 "bound_rst7_sha256": $FRAME_SHA_JSON,
 "config": "$settings_path",
 "config_sha256": "$got_cfg_sha",
 "job": "${SLURM_ARRAY_JOB_ID:-none}",
 "array_task": "${SLURM_ARRAY_TASK_ID}",
 "host": "$(hostname)",
 "started": "$(date -Is)"}
JSON

export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYMBAR_DISABLE_JAX=1
export PYTHONPATH="$SCRIPTS${PYTHONPATH:+:$PYTHONPATH}"
export MPLCONFIGDIR="${TMPDIR:-/tmp}/matplotlib-${SLURM_JOB_ID:-local}"

set +u
source /home/ben/miniforge3/etc/profile.d/conda.sh
conda activate /home/ben/miniforge3/envs/openfe2
export PATH="/home/ben/miniforge3/envs/openfe2/bin:$PATH"
set -u

echo "[hsp90-of-slice] task=$task edge=$edge_id mode=$water_mode regime=$regime rb=$allow_ring_breaking seed=$run_seed"

set +e
(
  set -euo pipefail
  prep_args=(
    --receptor-pdb "$RECEPTOR_PDB"
    --water-mode "$water_mode"
    --graphml "$GRAPHML_PATH"
    --edge-id "$edge_id"
    --state-a "$ligand_a"
    --state-b "$ligand_b"
    --settings "$settings_path"
    --pocket-centre "$POCKET_CENTRE"
    --output-dir "$RUN_DIR/setup"
  )
  if [ "$water_mode" = "gcmc_seeded" ]; then
    prep_args+=(--bound-prmtop "$BOUND_PRMTOP" --bound-rst7 "$BOUND_RST7")
  fi
  if [ "$allow_ring_breaking" = "1" ]; then
    prep_args+=(--allow-ring-breaking)
  fi
  /home/ben/miniforge3/envs/openfe2/bin/python -u "$SCRIPTS/prepare_fep.py" "${prep_args[@]}"

  /home/ben/miniforge3/envs/openfe2/bin/python -u "$SCRIPTS/run_fep_leg.py" \
    --transformation "$RUN_DIR/setup/complex_transformation.json" \
    --leg bound \
    --output-dir "$RUN_DIR/bound" \
    --platform CUDA \
    --seed "$run_seed"

  /home/ben/miniforge3/envs/openfe2/bin/python -u "$SCRIPTS/run_fep_leg.py" \
    --transformation "$RUN_DIR/setup/solvent_transformation.json" \
    --leg free \
    --output-dir "$RUN_DIR/free" \
    --platform CUDA \
    --seed "$run_seed"

  /home/ben/miniforge3/envs/openfe2/bin/python -u "$SCRIPTS/analyse_fep.py" \
    --bound-output "$RUN_DIR/bound" \
    --free-output "$RUN_DIR/free" \
    --edge-id "$edge_id" \
    --output "$RUN_DIR/analysis.json"
)
rc=$?
set -e

echo "{\"exit\": $rc, \"ended\": \"$(date -Is)\", \"job\": \"${SLURM_ARRAY_JOB_ID:-none}\"}" > "$RUN_DIR/ended.json"
if [ "$rc" -eq 0 ]; then
  /home/ben/miniforge3/envs/openfe2/bin/python -u "$ROOT/check_hsp90_openfe_run.py" \
    --run-dir "$RUN_DIR" \
    --expected-config-sha "$got_cfg_sha" \
    --expected-water-mode "$water_mode"
fi
exit "$rc"
