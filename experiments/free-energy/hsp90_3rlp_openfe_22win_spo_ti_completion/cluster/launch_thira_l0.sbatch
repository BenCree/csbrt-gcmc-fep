#!/bin/bash
#SBATCH --job-name=hsp90-22w-l0
#SBATCH --output=/work/ben/hsp90_openfe_22win_runs/logs/%x_%j.out
#SBATCH --error=/work/ben/hsp90_openfe_22win_runs/logs/%x_%j.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --nodelist=l0
#SBATCH --cpus-per-task=2
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --nice=200

set -euo pipefail

ROOT=/work/ben/hsp90_openfe_22win_runs
OPENFE_PY=/home/ben/miniforge3/envs/openfe2/bin/python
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
export CUDA_CACHE_PATH="$ROOT/cuda_cache"
export OPENMM_CACHE_DIR="$ROOT/openmm_cache"

run_one() {
  local tid="$1"
  local ttmp="$ROOT/tmp/job_${SLURM_JOB_ID:-local}_task_${tid}"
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
    > "$ROOT/logs/task_${tid}.log" 2>&1
}

run_one 5 &
pid5=$!
run_one 6 &
pid6=$!

rc=0
wait "$pid5" || rc=$?
wait "$pid6" || rc=$?
exit "$rc"
