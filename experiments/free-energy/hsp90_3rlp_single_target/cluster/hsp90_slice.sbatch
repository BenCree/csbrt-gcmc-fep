#!/bin/bash
#SBATCH --job-name=hsp90-slice
#SBATCH --output=/work/ben/hsp90_3rlp_single_target/logs/%x_%A_%a.out
#SBATCH --error=/work/ben/hsp90_3rlp_single_target/logs/%x_%A_%a.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --exclude=g0,g1,m0,h0,h1,i0,i1,j0,j1
#
# Stage-1 12-Task RBFE Validation Slice on hsp90_kung (3RLP):
#   3 archetype edges x 4 water_modes (unseeded_dry, crystal_retained,
#   gcmc_seeded, gcmc_active), 0.25 ns/window x 11 lambda windows.
# Concurrency capped via --array=0-11%8 across idle nodes k0,k1,k2,l0.
set -euo pipefail

ROOT=/work/ben/hsp90_3rlp_single_target
SCRIPTS="$ROOT/scripts"
MANIFEST="$ROOT/manifests/slice_12_tasks.tsv"
SHA_NOGCMC="1ee5c3fa70de10add1f169775af6d259c5fec860d354bbc0355253a2f8e785a5"
SHA_GCMC="935189402cdbe6fbb3a55a694a3e55dca69aca796d4d486027617db6a96673db"

: "${SLURM_ARRAY_TASK_ID:?submit as --array=0-11%8}"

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
state_a="$(printf '%s' "$row" | cut -f10)"
state_b="$(printf '%s' "$row" | cut -f11)"
prep_a="$(printf '%s' "$row" | cut -f12)"
prep_b="$(printf '%s' "$row" | cut -f13)"
s0_dir="$(printf '%s' "$row" | cut -f14)"
config_path="$(printf '%s' "$row" | cut -f15)"

[ -n "$run_seed" ] && [ "$run_seed" -ge 1 ] || refuse "invalid run_seed $run_seed"
[ -f "$config_path" ] || refuse "missing config $config_path"

got_cfg_sha="$(sha256sum "$config_path" | cut -d' ' -f1)"
if [ "$water_mode" = "gcmc_active" ]; then
  [ "$got_cfg_sha" = "$SHA_GCMC" ] || refuse "gcmc config sha $got_cfg_sha != $SHA_GCMC"
  FEP_GCMC=1
else
  [ "$got_cfg_sha" = "$SHA_NOGCMC" ] || refuse "nogcmc config sha $got_cfg_sha != $SHA_NOGCMC"
  FEP_GCMC=0
fi

if [ "$water_mode" = "gcmc_seeded" ]; then
  BOUND_PRMTOP="$s0_dir/prod/hsp90_${state_a}-production-final.prmtop"
  BOUND_RST7="$s0_dir/prod/hsp90_${state_a}-production-final.rst7"
  [ -f "$BOUND_PRMTOP" ] && [ -f "$BOUND_RST7" ] || refuse "missing S0 handoff in $s0_dir"
else
  BOUND_PRMTOP="$prep_a/hsp90_${state_a}_solvated.prmtop"
  BOUND_RST7="$prep_a/hsp90_${state_a}_solvated.inpcrd"
  [ -f "$BOUND_PRMTOP" ] && [ -f "$BOUND_RST7" ] || refuse "missing prep handoff in $prep_a"
fi
FRAME_SHA="$(sha256sum "$BOUND_RST7" | cut -d' ' -f1)"

RUN_DIR="$ROOT/runs_slice/$water_mode/rep${replicate}/$edge_id"
mkdir -p "$RUN_DIR"

# Write receipt BEFORE work so any interrupted task is identifiable.
cat > "$RUN_DIR/receipt.json" <<JSON
{"experiment": "hsp90_3rlp_single_target",
 "task": $task,
 "edge_index": $edge_index,
 "edge_id": "$edge_id",
 "water_mode": "$water_mode",
 "regime": "$regime",
 "allow_ring_breaking": $allow_ring_breaking,
 "replicate": $replicate,
 "run_seed": $run_seed,
 "gcmc_seed": $gcmc_seed,
 "state_a": "$state_a",
 "state_b": "$state_b",
 "prep_a": "$prep_a",
 "prep_b": "$prep_b",
 "bound_prmtop": "$BOUND_PRMTOP",
 "bound_rst7": "$BOUND_RST7",
 "bound_rst7_sha256": "$FRAME_SHA",
 "config": "$config_path",
 "config_sha256": "$got_cfg_sha",
 "fep_gcmc": $FEP_GCMC,
 "job": "${SLURM_ARRAY_JOB_ID:-none}",
 "array_task": "${SLURM_ARRAY_TASK_ID}",
 "host": "$(hostname)",
 "started": "$(date -Is)"}
JSON

export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
export PYMBAR_DISABLE_JAX=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/matplotlib-${SLURM_JOB_ID:-local}"

set +u
source /home/moshe/miniforge3/etc/profile.d/conda.sh
conda activate /home/moshe/miniforge3/envs/automated-fep
export PATH="/home/moshe/miniforge3/envs/automated-fep/bin:/home/moshe/miniforge3/envs/cry-loch-babel/bin:$PATH"
export AMBERHOME="/home/moshe/miniforge3/envs/automated-fep"
set -u

echo "[hsp90-slice] task=$task edge=$edge_id mode=$water_mode regime=$regime rb=$allow_ring_breaking seed=$run_seed"

set +e
(
  set -euo pipefail
  prep_args=(
    --state-a-preparation "$prep_a"
    --state-b-preparation "$prep_b"
    --output-dir "$RUN_DIR/setup"
    --edge-id "$edge_id"
  )
  if [ "$water_mode" = "gcmc_seeded" ]; then
    prep_args+=(--bound-prmtop "$BOUND_PRMTOP" --bound-rst7 "$BOUND_RST7")
  fi
  if [ "$allow_ring_breaking" = "1" ]; then
    prep_args+=(--allow-ring-breaking)
  fi
  python -u "$SCRIPTS/prepare_fep.py" "${prep_args[@]}"

  bound_args=(
    --stream "$RUN_DIR/setup/${edge_id}_bound.bss"
    --config "$config_path"
    --output-dir "$RUN_DIR/bound"
    --leg bound
    --platform cuda
    --max-gpus 1
    --seed "$run_seed"
  )
  if [ "$FEP_GCMC" = "1" ]; then
    bound_args+=(
      --gcmc-bound
      --gcmc-selection "resname LIG"
      --gcmc-radius "8 A"
      --gcmc-num-waters 45
      --gcmc-frequency "10 ps"
    )
  fi
  if [ "$allow_ring_breaking" = "1" ]; then
    bound_args+=(--allow-ring-breaking)
  fi
  python -u "$SCRIPTS/run_fep_leg.py" "${bound_args[@]}"

  free_args=(
    --stream "$RUN_DIR/setup/${edge_id}_free.bss"
    --config "$config_path"
    --output-dir "$RUN_DIR/free"
    --leg free
    --platform cuda
    --max-gpus 1
    --seed "$run_seed"
  )
  if [ "$allow_ring_breaking" = "1" ]; then
    free_args+=(--allow-ring-breaking)
  fi
  python -u "$SCRIPTS/run_fep_leg.py" "${free_args[@]}"

  python -u "$SCRIPTS/analyse_fep.py" \
    --bound-output "$RUN_DIR/bound" \
    --free-output "$RUN_DIR/free" \
    --edge-id "$edge_id" \
    --output "$RUN_DIR/analysis.json"
)
rc=$?
set -e

echo "{\"exit\": $rc, \"ended\": \"$(date -Is)\", \"job\": \"${SLURM_ARRAY_JOB_ID:-none}\"}" > "$RUN_DIR/ended.json"
if [ "$rc" -eq 0 ]; then
  python -u "$ROOT/check_hsp90_run.py" \
    --run-dir "$RUN_DIR" \
    --expected-config-sha "$got_cfg_sha" \
    --expected-water-mode "$water_mode"
fi
exit "$rc"
