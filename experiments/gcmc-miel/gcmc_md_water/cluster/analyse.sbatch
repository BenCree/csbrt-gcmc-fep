#!/bin/bash
# Per-receptor analysis of GCMC-then-MD (code/md_water.py): pocket and bulk water
# residence and RMSD, and plain-MD occupancy of GCMC sites and random points.
# CPU only; reads the DCD where it was written. One array task per receptor.
#SBATCH --job-name=gcmc_md_an
#SBATCH --partition=all
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --output=/work/ben/gcmc_md_water/logs/analyse_%A_%a.out
set -uo pipefail
ROOT=${ROOT:?}
PY=$HOME/miniforge3/envs/mdwater/bin/python      # grand env pandas does not import on thira
export LD_LIBRARY_PATH=$HOME/miniforge3/envs/mdwater/lib:${LD_LIBRARY_PATH:-}
CODE=/work/ben/gcmc-miel/gcmc_md_water/code
mapfile -t CODES < <(cd /work/ben/pla15_water_sites/prepared && ls -d */ | tr -d / | sort)
C=${CODES[${SLURM_ARRAY_TASK_ID:?}]}
[ -s "$ROOT/runs/$C/md.log" ] || { echo "$C: no MD, nothing to analyse"; exit 0; }
"$PY" "$CODE/md_water.py" --run "$ROOT/runs/$C" --code "$C" --out "$ROOT/analysis"
echo "rc=$?"
