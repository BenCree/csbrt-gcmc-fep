#!/bin/bash
#SBATCH --job-name=hsp90-of-prep
#SBATCH --output=/work/ben/hsp90_3rlp_openfe/logs/%x_%A_%a.out
#SBATCH --error=/work/ben/hsp90_3rlp_openfe/logs/%x_%A_%a.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --exclude=g0,g1,m0
#
# Idempotently prepare all 11 hsp90_kung (3RLP) AmberTools solvated systems
# (gcmc_seeded receptor + ligand) for Stage-2 S0 Loch GCMC runs. CPU-only.
set -euo pipefail

ROOT=/work/ben/hsp90_3rlp_openfe
SCRIPTS="$ROOT/csbrt_src"
MANIFEST="$ROOT/manifests/prep_11_ligands.tsv"
CONTEXT_PENDING="$ROOT/context.pending.toml"
PINNED_PENDING_SHA="424cef5bd9f6477791ef472a6365811350713969a6ff1f25665a4f249ce80442"

: "${SLURM_ARRAY_TASK_ID:?submit as --array=0-10%8}"
refuse() { echo "REFUSED: $*" >&2; exit 2; }

[ -f "$MANIFEST" ] || refuse "missing $MANIFEST"
[ -f "$CONTEXT_PENDING" ] || refuse "missing $CONTEXT_PENDING"
got_pending_sha="$(sha256sum "$CONTEXT_PENDING" | cut -d' ' -f1)"
[ "$got_pending_sha" = "$PINNED_PENDING_SHA" ] || refuse "context.pending.toml sha $got_pending_sha != $PINNED_PENDING_SHA"

row="$(awk -F '\t' -v t="$SLURM_ARRAY_TASK_ID" 'NR > 1 && $1 == t {gsub(/\r/, ""); print; exit}' "$MANIFEST")"
[ -n "$row" ] || refuse "no row for task $SLURM_ARRAY_TASK_ID in $MANIFEST"

TASK="$(printf '%s' "$row" | cut -f1)"
LIGAND_NAME="$(printf '%s' "$row" | cut -f2)"
SLUG="$(printf '%s' "$row" | cut -f3)"
PREFIX="$(printf '%s' "$row" | cut -f4)"
RECEPTOR_PDB="$(printf '%s' "$row" | cut -f5)"
LIGANDS_SDF="$(printf '%s' "$row" | cut -f6)"
WATER_MODE="$(printf '%s' "$row" | cut -f7)"
SOLV_PAD="$(printf '%s' "$row" | cut -f8)"

[ -f "$RECEPTOR_PDB" ] || refuse "missing $RECEPTOR_PDB"
[ -f "$LIGANDS_SDF" ] || refuse "missing $LIGANDS_SDF"

PREP_DIR="$ROOT/prep/$SLUG"
mkdir -p "$PREP_DIR"

SOLV_TOP="$PREP_DIR/${PREFIX}_solvated.prmtop"
SOLV_RST="$PREP_DIR/${PREFIX}_solvated.inpcrd"
COMP_JSON="$PREP_DIR/preparation.complete.json"

if [ -s "$SOLV_TOP" ] && [ -s "$SOLV_RST" ] && [ -s "$COMP_JSON" ] && grep -q '"completed"' "$COMP_JSON"; then
  echo "[hsp90-of-prep] task=$TASK slug=$SLUG already prepared ($SOLV_TOP, $SOLV_RST); skipping"
  exit 0
fi

LIG_SDF="$PREP_DIR/ligand_source.sdf"
awk -v name="$LIGAND_NAME" '
  NR == 1 || prev_end {
    in_rec = ($0 == name)
    rec = $0 ORS
    prev_end = 0
    next
  }
  { rec = rec $0 ORS }
  $0 == "$$$$" {
    if (in_rec) {
      printf "%s", rec
      found = 1
      exit
    }
    prev_end = 1
    in_rec = 0
  }
  END { if (!found) exit 1 }
' "$LIGANDS_SDF" > "$LIG_SDF" || refuse "failed to extract $LIGAND_NAME from $LIGANDS_SDF"
[ -s "$LIG_SDF" ] || refuse "empty extracted SDF $LIG_SDF"

export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export PYTHONPATH="$SCRIPTS${PYTHONPATH:+:$PYTHONPATH}"
set +u
source /home/moshe/miniforge3/etc/profile.d/conda.sh
conda activate /home/moshe/miniforge3/envs/cry-loch-babel
export PATH="/home/moshe/miniforge3/envs/cry-loch-babel/bin:$PATH"
export AMBERHOME="/home/moshe/miniforge3/envs/cry-loch-babel"
set -u

echo "[hsp90-of-prep] task=$TASK ligand='$LIGAND_NAME' slug=$SLUG prefix=$PREFIX mode=$WATER_MODE pad=$SOLV_PAD"
/home/moshe/miniforge3/envs/cry-loch-babel/bin/python -u "$SCRIPTS/prepare_system.py" \
  --receptor "$RECEPTOR_PDB" \
  --ligand "$LIG_SDF" \
  --output-dir "$PREP_DIR" \
  --prefix "$PREFIX" \
  --water-mode "$WATER_MODE" \
  --solvent-padding "$SOLV_PAD"

[ -s "$SOLV_TOP" ] || refuse "missing or empty $SOLV_TOP after prepare_system.py"
[ -s "$SOLV_RST" ] || refuse "missing or empty $SOLV_RST after prepare_system.py"
[ -s "$COMP_JSON" ] && grep -q '"completed"' "$COMP_JSON" || refuse "missing completed marker $COMP_JSON"
echo "[hsp90-of-prep] task=$TASK slug=$SLUG COMPLETE"
