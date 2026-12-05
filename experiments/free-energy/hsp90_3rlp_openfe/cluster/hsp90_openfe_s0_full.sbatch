#!/bin/bash
#SBATCH --job-name=hsp90-of-s0-full
#SBATCH --output=/work/ben/hsp90_3rlp_openfe/logs/%x_%A_%a.out
#SBATCH --error=/work/ben/hsp90_3rlp_openfe/logs/%x_%A_%a.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --exclude=g0,g1,m0
#
# Stage-2 calibrated 0.5 ns Loch GCMC S0 runs (2,000 attempts/cycle, 0.2 ps cadence)
# for all 11 hsp90_kung ligands x R=5 replicates (55 runs total).
set -euo pipefail

ROOT=/work/ben/hsp90_3rlp_openfe
SCRIPTS="$ROOT/csbrt_src"
MANIFEST="$ROOT/manifests/s0_55_runs.tsv"
CONTEXT_PENDING="$ROOT/context.pending.toml"
PINNED_PENDING_SHA="424cef5bd9f6477791ef472a6365811350713969a6ff1f25665a4f249ce80442"

: "${SLURM_ARRAY_TASK_ID:?submit as --array=0-54%8}"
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
REP="$(printf '%s' "$row" | cut -f4)"
EQ_SEED="$(printf '%s' "$row" | cut -f5)"
PROD_SEED="$(printf '%s' "$row" | cut -f6)"

[ -n "$EQ_SEED" ] && [ "$EQ_SEED" -ge 1 ] || refuse "invalid eq_seed $EQ_SEED"
[ -n "$PROD_SEED" ] && [ "$PROD_SEED" -ge 1 ] || refuse "invalid prod_seed $PROD_SEED"

PREP_DIR="$ROOT/prep/$SLUG"
S0_DIR="$ROOT/s0_full/$SLUG/rep${REP}"
EQ_DIR="$S0_DIR/eq"
PROD_DIR="$S0_DIR/prod"
mkdir -p "$EQ_DIR" "$PROD_DIR"

PROD_COMP="$PROD_DIR/production.complete.json"
FINAL_TOP="$PROD_DIR/hsp90_${SLUG}-production-final.prmtop"
FINAL_RST="$PROD_DIR/hsp90_${SLUG}-production-final.rst7"

if [ -s "$PROD_COMP" ] && grep -q '"completed"' "$PROD_COMP" && [ -s "$FINAL_TOP" ] && [ -s "$FINAL_RST" ]; then
  echo "[hsp90-of-s0-full] task=$TASK slug=$SLUG rep=$REP already completed ($PROD_COMP); skipping"
  exit 0
fi

SOLV_TOP="$PREP_DIR/hsp90_${SLUG}_solvated.prmtop"
SOLV_RST="$PREP_DIR/hsp90_${SLUG}_solvated.inpcrd"
[ -s "$SOLV_TOP" ] && [ -s "$SOLV_RST" ] || refuse "missing solvated prep for $SLUG in $PREP_DIR"

SOLV_TOP_SHA="$(sha256sum "$SOLV_TOP" | cut -d' ' -f1)"
SOLV_RST_SHA="$(sha256sum "$SOLV_RST" | cut -d' ' -f1)"

cat > "$S0_DIR/receipt.json" <<JSON
{"experiment": "hsp90_3rlp_openfe",
 "stage": "stage2_s0",
 "task": $TASK,
 "ligand_name": "$LIGAND_NAME",
 "slug": "$SLUG",
 "replicate": $REP,
 "eq_seed": $EQ_SEED,
 "prod_seed": $PROD_SEED,
 "solvated_prmtop": "$SOLV_TOP",
 "solvated_prmtop_sha256": "$SOLV_TOP_SHA",
 "solvated_inpcrd": "$SOLV_RST",
 "solvated_inpcrd_sha256": "$SOLV_RST_SHA",
 "context_pending_sha256": "$got_pending_sha",
 "job": "${SLURM_ARRAY_JOB_ID:-none}",
 "array_task": "${SLURM_ARRAY_TASK_ID}",
 "host": "$(hostname)",
 "started": "$(date -Is)"}
JSON

export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
export PYTHONPATH="$SCRIPTS${PYTHONPATH:+:$PYTHONPATH}"
set +u
source /home/moshe/miniforge3/etc/profile.d/conda.sh
conda activate /home/moshe/miniforge3/envs/cry-loch-babel
export PATH="/home/moshe/miniforge3/envs/cry-loch-babel/bin:$PATH"
export AMBERHOME="/home/moshe/miniforge3/envs/cry-loch-babel"
set -u

echo "[hsp90-of-s0-full] task=$TASK slug=$SLUG rep=$REP eq_seed=$EQ_SEED prod_seed=$PROD_SEED"
/home/moshe/miniforge3/envs/cry-loch-babel/bin/python -u "$SCRIPTS/ev71_equilibrate.py" \
  --prmtop "$SOLV_TOP" \
  --rst7 "$SOLV_RST" \
  --output-dir "$EQ_DIR" \
  --prefix "hsp90_${SLUG}" \
  --seed "$EQ_SEED" \
  --uvt1-cycles 50 \
  --uvt1-attempts 500 \
  --uvt1-md-steps 5 \
  --uvt1-report-interval 50 \
  --npt-steps 50000 \
  --npt-report-interval 2500 \
  --uvt2-cycles 50 \
  --uvt2-attempts 200 \
  --uvt2-md-steps 500 \
  --uvt2-report-interval 500

EQ_TOP="$EQ_DIR/hsp90_${SLUG}_uvt2.prmtop"
EQ_RST="$EQ_DIR/hsp90_${SLUG}_uvt2.rst7"
[ -s "$EQ_TOP" ] && [ -s "$EQ_RST" ] || refuse "missing equilibrated handoff for $SLUG rep $REP"

echo "[hsp90-of-s0-full] Running calibrated 0.5 ns GCMC production (2000 attempts/cycle, 0.2 ps cadence)"
/home/moshe/miniforge3/envs/cry-loch-babel/bin/python -u "$SCRIPTS/ev71_production.py" \
  --prmtop "$EQ_TOP" \
  --rst7 "$EQ_RST" \
  --output-dir "$PROD_DIR" \
  --prefix "hsp90_${SLUG}" \
  --seed "$PROD_SEED" \
  --cycles 2500 \
  --md-steps 100 \
  --attempts 2000 \
  --batch-size 500 \
  --report-interval 500 | tee "$PROD_DIR/production.stdout.log"

[ -s "$PROD_COMP" ] && grep -q '"completed"' "$PROD_COMP" || refuse "missing completed marker $PROD_COMP"
[ -s "$FINAL_TOP" ] && [ -s "$FINAL_RST" ] || refuse "missing final production handoff in $PROD_DIR"
echo "[hsp90-of-s0-full] task=$TASK ($SLUG rep$REP) COMPLETE"
