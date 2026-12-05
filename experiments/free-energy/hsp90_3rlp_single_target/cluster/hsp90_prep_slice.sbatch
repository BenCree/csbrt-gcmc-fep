#!/bin/bash
#SBATCH --job-name=hsp90-prep
#SBATCH --output=/work/ben/hsp90_3rlp_single_target/logs/%x_%A_%a.out
#SBATCH --error=/work/ben/hsp90_3rlp_single_target/logs/%x_%A_%a.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:45:00
#SBATCH --exclude=g0,g1,m0,h0,h1,i0,i1,j0,j1
#
# Prepare the 6 Stage-1 slice ligands across one water_mode per array task (0..3).
set -euo pipefail

ROOT=/work/ben/hsp90_3rlp_single_target
SCRIPTS="$ROOT/scripts"
LIG_DIR="$ROOT/inputs/ligands"
MODES=(unseeded_dry crystal_retained gcmc_seeded gcmc_active)
LIGS=(cmpd_7 cmpd_9 cmpd_10 cmpd_12 cmpd_16 cmpd_17)

: "${SLURM_ARRAY_TASK_ID:?submit as --array=0-3}"
MODE="${MODES[$SLURM_ARRAY_TASK_ID]}"

if [ "$MODE" = "unseeded_dry" ]; then
  RECEPTOR="$ROOT/inputs/hsp90_kung_unseeded_dry.pdb"
else
  RECEPTOR="$ROOT/inputs/hsp90_kung_3rlp_crystal.pdb"
fi

export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
set +u
source /home/moshe/miniforge3/etc/profile.d/conda.sh
conda activate /home/moshe/miniforge3/envs/cry-loch-babel
export PATH="/home/moshe/miniforge3/envs/cry-loch-babel/bin:$PATH"
export AMBERHOME="/home/moshe/miniforge3/envs/cry-loch-babel"
set -u

for SLUG in "${LIGS[@]}"; do
  OUT_DIR="$ROOT/prep/$MODE/$SLUG"
  echo "[hsp90-prep] mode=$MODE ligand=$SLUG -> $OUT_DIR"
  python -u "$SCRIPTS/prepare_system.py" \
    --receptor "$RECEPTOR" \
    --ligand "$LIG_DIR/${SLUG}.sdf" \
    --output-dir "$OUT_DIR" \
    --prefix "hsp90_${SLUG}" \
    --water-mode "$MODE" \
    --solvent-padding 10.0 \
    --gcmc-radius "8 A" \
    --gcmc-frequency "10 ps"
done
echo "[hsp90-prep] mode=$MODE COMPLETE"
