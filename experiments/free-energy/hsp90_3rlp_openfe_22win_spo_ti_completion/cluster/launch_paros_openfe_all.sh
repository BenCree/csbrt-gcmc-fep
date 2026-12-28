#!/bin/bash
set -euo pipefail

EXP=/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe_22win_spo_ti_completion
ROOT=/home/ben/hsp90_openfe_22win_runs
OPENFE_PY=/home/ben/miniforge3/envs/openfe2/bin/python
MANIFEST="$EXP/data/manifests/openfe_22win_12tasks.tsv"
SETTINGS="$EXP/cluster/configs/openfe_22win_overlap_settings.yaml"
FALLBACK="$EXP/cluster/configs/openfe_22win_overlap_nan_fallback_settings.yaml"
RECEPTOR="$EXP/data/hsp90_kung_3rlp_crystal.pdb"
GRAPHML="/home/ben/code/shared/data/benchmarks/IndustryBenchmarks2024/industry_benchmarks/input_structures/prepared_structures/water_set/hsp90_kung/ligand_network.graphml"
CSBRT_SRC="/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt"
SHIM_DIR="$EXP/scripts/openfe_thermo_shim"
RUNNER="$EXP/scripts/run_openfe_22win_task.py"
S0_ROOT="$ROOT/s0_screened_spo/cmpd_16"

mkdir -p "$ROOT/logs" "$ROOT/tmp" "$ROOT/cuda_cache" "$ROOT/openmm_cache"
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export PYMBAR_DISABLE_JAX=1
export CUDA_VISIBLE_DEVICES=0
export CUDA_CACHE_PATH="$ROOT/cuda_cache"
export OPENMM_CACHE_DIR="$ROOT/openmm_cache"

run_one() {
  local tid="$1"
  local ttmp="$ROOT/tmp/paros_task_${tid}"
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
    --s0-root "$S0_ROOT" \
    --platform CUDA \
    > "$ROOT/logs/task_${tid}.log" 2>&1
}

slot_a() {
  for tid in 0 2 4; do
    run_one "$tid"
  done
}

slot_b() {
  for tid in 1 3; do
    run_one "$tid"
  done
}

slot_a &
pida=$!
slot_b &
pidb=$!

rc=0
wait "$pida" || rc=$?
wait "$pidb" || rc=$?
exit "$rc"
