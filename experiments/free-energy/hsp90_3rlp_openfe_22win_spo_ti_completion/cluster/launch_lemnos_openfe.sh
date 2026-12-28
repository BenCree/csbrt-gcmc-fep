#!/bin/bash
set -euo pipefail

ROOT=/home/ben/work/hsp90_openfe_22win_runs
OPENFE_PY=/home/ben/miniforge3/envs/openfe-sm121/bin/python
MANIFEST="$ROOT/manifests/openfe_22win_12tasks.tsv"
SETTINGS="$ROOT/cluster/configs/openfe_22win_overlap_settings.yaml"
FALLBACK="$ROOT/cluster/configs/openfe_22win_overlap_nan_fallback_settings.yaml"
RECEPTOR="$ROOT/inputs/hsp90_kung_3rlp_crystal.pdb"
GRAPHML="$ROOT/inputs/ligand_network.graphml"
CSBRT_SRC="$ROOT/csbrt_src"
SHIM_DIR="$ROOT/scripts/openfe_thermo_shim"
RUNNER="$ROOT/scripts/run_openfe_22win_task.py"

mkdir -p "$ROOT/logs" "$ROOT/tmp" "$ROOT/cuda_cache" "$ROOT/openmm_cache"
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export PYMBAR_DISABLE_JAX=1
export CUDA_VISIBLE_DEVICES=0
export CUDA_CACHE_PATH="$ROOT/cuda_cache"
export OPENMM_CACHE_DIR="$ROOT/openmm_cache"

if [ "$#" -lt 1 ]; then
  echo "Usage: $0 <task_id> [<task_id> ...]" >&2
  exit 2
fi

pids=()
for tid in "$@"; do
  ttmp="$ROOT/tmp/lemnos_task_${tid}"
  mkdir -p "$ttmp"
  TMPDIR="$ttmp" "$OPENFE_PY" -u "$RUNNER" \
    --manifest "$MANIFEST" \
    --task-id "$tid" \
    --work-root "$ROOT" \
    --receptor-pdb "$RECEPTOR" \
    --graphml "$GRAPHML" \
    --settings "$SETTINGS" \
    --fallback-settings "$FALLBACK" \
    --csbrt-src "$CSBRT_SRC" \
    --shim-dir "$SHIM_DIR" \
    --python-bin "$OPENFE_PY" \
    --platform CUDA \
    > "$ROOT/logs/task_${tid}.log" 2>&1 &
  pids+=("$!")
done

rc=0
for pid in "${pids[@]}"; do
  wait "$pid" || rc=$?
done
exit "$rc"
