#!/usr/bin/env bash
# Submit a multi-replica 36-window Loch GCI campaign as a throttled Slurm GPU array,
# followed by dependent multi-replica aggregation (`combine_replicas.py`) and
# ClaimCheck Ross-2015-vs-Ross-2017 ablation/bootstrap evaluation.
#
# Defaults to --dry-run safety if --execute is not passed, and keeps CSBRT_SYNC=0
# so unmerged branch fixes are never overwritten by GitHub `main`.

set -euo pipefail

PIPE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export CSBRT_SYNC="${CSBRT_SYNC:-0}"

PRMTOP=""
RST7=""
PREFIX=""
RUN_ROOT=""
CENTRE_X=""
CENTRE_Y=""
CENTRE_Z=""
RADIUS="4.0"
NUM_GHOSTS="100"
REPLICATES=6
BATCH=12
SMOKE=0
DRY_RUN=1
PARTITION=""
ACCOUNT=""
QOS=""
GCI_ENV="${GCI_ENV:-csbrt}"

while [ $# -gt 0 ]; do
  case "$1" in
    --prmtop)      PRMTOP="$2"; shift 2 ;;
    --rst7)        RST7="$2"; shift 2 ;;
    --prefix)      PREFIX="$2"; shift 2 ;;
    --run-root)    RUN_ROOT="$2"; shift 2 ;;
    --centre)      CENTRE_X="$2"; CENTRE_Y="$3"; CENTRE_Z="$4"; shift 4 ;;
    --radius)      RADIUS="$2"; shift 2 ;;
    --num-ghosts)  NUM_GHOSTS="$2"; shift 2 ;;
    --replicates)  REPLICATES="$2"; shift 2 ;;
    --batch)       BATCH="$2"; shift 2 ;;
    --smoke)       SMOKE=1; shift ;;
    --execute)     DRY_RUN=0; shift ;;
    --dry-run)     DRY_RUN=1; shift ;;
    --partition)   PARTITION="$2"; shift 2 ;;
    --account)     ACCOUNT="$2"; shift 2 ;;
    --qos)         QOS="$2"; shift 2 ;;
    --env)         GCI_ENV="$2"; shift 2 ;;
    *) echo "Unknown flag: $1" >&2; exit 2 ;;
  esac
done

for req in PRMTOP RST7 PREFIX RUN_ROOT CENTRE_X CENTRE_Y CENTRE_Z; do
  if [ -z "${!req}" ]; then
    echo "Missing required argument: $req" >&2
    exit 2
  fi
done

TOTAL_TASKS=$(( REPLICATES * 36 ))
LAST_IDX=$(( TOTAL_TASKS - 1 ))

SLURM_OPTS=(--array="0-${LAST_IDX}%${BATCH}" --output="$RUN_ROOT/_logs/gci_%A_%a.log")
[ -n "$PARTITION" ] && SLURM_OPTS+=(--partition="$PARTITION")
[ -n "$ACCOUNT" ]   && SLURM_OPTS+=(--account="$ACCOUNT")
[ -n "$QOS" ]       && SLURM_OPTS+=(--qos="$QOS")

EXPORT_VARS="ALL,PIPE=$PIPE,PRMTOP=$PRMTOP,RST7=$RST7,PREFIX=$PREFIX,RUN_ROOT=$RUN_ROOT"
EXPORT_VARS="$EXPORT_VARS,CENTRE_X=$CENTRE_X,CENTRE_Y=$CENTRE_Y,CENTRE_Z=$CENTRE_Z"
EXPORT_VARS="$EXPORT_VARS,RADIUS=$RADIUS,NUM_GHOSTS=$NUM_GHOSTS,SMOKE=$SMOKE,GCI_ENV=$GCI_ENV"

echo "=== GCI Array Campaign Plan ==="
echo "  Prefix      : $PREFIX"
echo "  Inputs      : $PRMTOP | $RST7"
echo "  Sphere      : ($CENTRE_X, $CENTRE_Y, $CENTRE_Z) A, R = $RADIUS A, ghosts = $NUM_GHOSTS"
echo "  Shape       : $REPLICATES replicas x 36 windows = $TOTAL_TASKS GPU tasks (throttled %$BATCH)"
echo "  Mode        : $([ "$SMOKE" = 1 ] && echo 'SMOKE (4 ps/win)' || echo 'FULL PRODUCTION (5 ns + 250k moves/win)')"
echo "  Run root    : $RUN_ROOT"

CMD=(sbatch --parsable "${SLURM_OPTS[@]}" --export="$EXPORT_VARS" "$PIPE/gci_array.slurm")

if [ "$DRY_RUN" = 1 ]; then
  echo "[DRY-RUN] mkdir -p $RUN_ROOT/_logs"
  printf "[DRY-RUN] "; printf "%q " "${CMD[@]}"; echo
  echo "[DRY-RUN] Post-array ClaimCheck & Ross-2017 ablation:"
  echo "  for r in \$(seq 1 $REPLICATES); do"
  echo "    python $PIPE/benchmark_gci_ross2017.py --run-root $RUN_ROOT/rep\$r --prefix $PREFIX --output-json $RUN_ROOT/rep\$r/gci_ross2017_benchmark.json"
  echo "  done"
  echo "  python $PIPE/combine_replicas.py --replicas-root $RUN_ROOT --prefix $PREFIX --output-dir $RUN_ROOT/combined"
else
  mkdir -p "$RUN_ROOT/_logs"
  ARRAY_JOB=$("${CMD[@]}")
  echo "Submitted GCI array job: $ARRAY_JOB"
fi
