#!/usr/bin/env bash
# Master Staged Orchestrator for the ClaimCheck Hydration-Network & RBFE Large Campaign.
#
# Organizes execution into 5 gated stages (all defaulting to --dry-run, with CSBRT_SYNC=0
# enforced so unmerged branch fixes in prepare_fep.py and environment-fep.yml are preserved):
#
#   Stage 0 (preflight)          : CUDA/PTX check, prepare_fep.py frame_check gate, REX VRAM
#                                  probe, x7317a constraint test, & CRY1 dual-pocket prep.
#   Stage 1 (b1-ev71-relational) : Zero-GPU ClaimCheck relational network benchmark (CC-03, CC-04)
#                                  on verified 192-run EV-A71 MD archive + Ross-2017 GCI ablation (CC-02).
#   Stage 2 (b2-cry1-dual-pocket): Mammalian CRY1 Primary FAD Pocket & Secondary (CLOCK:BMAL1)
#                                  Pocket 6-replica Loch GCMC + 216-task arrayed GCI (CC-05, CC-06, CC-07).
#   Stage 3 (b3-fep-sweep)       : Staged SOMD2 H-REX / num_lambda sweep (CC-08) + 3-arm hydration
#                                  benchmark: fresh-solvation vs Loch-seeded vs active-GCMC (CC-09).
#   Stage 4 (b4-fep-full52)      : Full 52-edge EV-A71 Rowan network x 3 REX replicates benchmarked
#                                  against verified Rowan FEP DDGs & experimental pKD (CC-10).

set -euo pipefail

PIPE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$PIPE/../../.." && pwd)"
export CSBRT_SYNC=0

STAGE="all"
DRY_RUN=1
RUNS="${RUNS:-$HOME/cry/project_2/runs}"
EV71_SERIES_ROOT="${EV71_SERIES_ROOT:-$RUNS/ev71-density-series}"
EV71_EXP_CSV="${EV71_EXP_CSV:-}"
ROWAN_EDGES="${ROWAN_EDGES:-$REPO_ROOT/csbrt/fep_edges/rowan_xtal_edges_full.tsv}"
BATCH=12
REPLICATES_FEP=3
REPLICATES_GCMC=6
PARTITION=""
ACCOUNT=""
QOS=""

while [ $# -gt 0 ]; do
  case "$1" in
    --stage)       STAGE="$2"; shift 2 ;;
    --execute)     DRY_RUN=0; shift ;;
    --dry-run)     DRY_RUN=1; shift ;;
    --runs)        RUNS="$2"; shift 2 ;;
    --ev71-root)   EV71_SERIES_ROOT="$2"; shift 2 ;;
    --exp-csv)     EV71_EXP_CSV="$2"; shift 2 ;;
    --batch)       BATCH="$2"; shift 2 ;;
    --partition)   PARTITION="$2"; shift 2 ;;
    --account)     ACCOUNT="$2"; shift 2 ;;
    --qos)         QOS="$2"; shift 2 ;;
    *) echo "Unknown argument: $1" >&2; exit 2 ;;
  esac
done

run_or_print() {
  if [ "$DRY_RUN" = 1 ]; then
    printf "[DRY-RUN] "; printf "%q " "$@"; echo
  else
    "$@"
  fi
}

SLURM_EXTRA=()
[ -n "$PARTITION" ] && SLURM_EXTRA+=(--partition "$PARTITION")
[ -n "$ACCOUNT" ]   && SLURM_EXTRA+=(--account "$ACCOUNT")
[ -n "$QOS" ]       && SLURM_EXTRA+=(--qos "$QOS")

echo "=================================================================="
echo " ClaimCheck Large Benchmark & Discovery Campaign (CSBRT_SYNC=0)"
echo " Stage: $STAGE | Mode: $([ "$DRY_RUN" = 1 ] && echo 'DRY-RUN' || echo 'EXECUTE')"
echo "=================================================================="

if [[ "$STAGE" == "preflight" || "$STAGE" == "all" ]]; then
  echo
  echo "--- [Stage 0] Preflight Gates & CRY1 Dual-Pocket Structural Repair ---"
  run_or_print python "$REPO_ROOT/protein_prep/scripts/prepare_cry1_dual_pocket.py" \
    --w399-state out \
    --output-dir "$REPO_ROOT/protein_prep/outputs/dual_pocket_benchmark"
  run_or_print python "$REPO_ROOT/protein_prep/scripts/prepare_cry1_dual_pocket.py" \
    --w399-state keep_in \
    --output-dir "$REPO_ROOT/protein_prep/outputs/dual_pocket_benchmark"
  echo "  [GPU Node Gate] Run interactively on target compute node before Stage 3/4:"
  echo "    srun --gres=gpu:1 --pty bash $PIPE/preflight_fep.sh"
  echo "    sbatch ${SLURM_EXTRA[*]} $REPO_ROOT/docs/constraint_test.slurm"
fi

if [[ "$STAGE" == "b1-ev71-relational" || "$STAGE" == "all" ]]; then
  echo
  echo "--- [Stage B1] Zero-GPU ClaimCheck Benchmark on Verified MD & Expt Data (CC-02, CC-03, CC-04) ---"
  EXP_ARGS=()
  [ -n "$EV71_EXP_CSV" ] && EXP_ARGS+=(--experimental-csv "$EV71_EXP_CSV")
  run_or_print python "$PIPE/relational_hydration_network.py" series \
    --series-root "$EV71_SERIES_ROOT" \
    "${EXP_ARGS[@]}" \
    --output-json "$RUNS/claimcheck_reports/CC03_CC04_ev71_relational_verdict.json"
fi

if [[ "$STAGE" == "b2-cry1-dual-pocket" || "$STAGE" == "all" ]]; then
  echo
  echo "--- [Stage B2] CRY1 Primary (FAD) & Secondary (CLOCK:BMAL1) Pocket GCMC + Arrayed GCI (CC-05, CC-06, CC-07) ---"
  # 2a. Primary FAD Pocket buried keystone water HOH A:628 GCI (after mapping into uvt2 frame via gci_map_centre.py)
  run_or_print bash "$PIPE/submit_gci_campaign.sh" \
    --prmtop "$RUNS/cry1_7dli_out/equilibration/cry1_7dli_uvt2.prmtop" \
    --rst7 "$RUNS/cry1_7dli_out/equilibration/cry1_7dli_uvt2.rst7" \
    --prefix "CRY1_FAD_HOH628" \
    --run-root "$RUNS/gci_cry1_fad_hoh628" \
    --centre -2.492 17.448 -27.823 \
    --radius 4.0 \
    --num-ghosts 100 \
    --replicates "$REPLICATES_GCMC" \
    --batch "$BATCH" \
    $([ "$DRY_RUN" = 1 ] && echo "--dry-run" || echo "--execute") \
    "${SLURM_EXTRA[@]}"

  # 2b. Secondary Pocket (CLOCK PAS-B W362 / Exon 11 cavity) arrayed GCI (R = 8.0 A, 213 ghosts)
  run_or_print bash "$PIPE/submit_gci_campaign.sh" \
    --prmtop "$RUNS/cry1_7dli_out/equilibration/cry1_7dli_uvt2.prmtop" \
    --rst7 "$RUNS/cry1_7dli_out/equilibration/cry1_7dli_uvt2.rst7" \
    --prefix "CRY1_SEC_POCKET" \
    --run-root "$RUNS/gci_cry1_secondary_pocket" \
    --centre -10.624 5.300 -21.215 \
    --radius 8.0 \
    --num-ghosts 213 \
    --replicates "$REPLICATES_GCMC" \
    --batch "$BATCH" \
    $([ "$DRY_RUN" = 1 ] && echo "--dry-run" || echo "--execute") \
    "${SLURM_EXTRA[@]}"
fi

if [[ "$STAGE" == "b3-fep-sweep" || "$STAGE" == "all" ]]; then
  echo
  echo "--- [Stage B3] Staged H-REX Noise-Floor Sweep (CC-08) & 3-Arm Hydration Control (CC-09) ---"
  # Stage 3a: Quiet baseline seed noise without GCMC (REX x num_lambda)
  run_or_print bash "$PIPE/submit_fep_hparam_sweep.sh" \
    --manifest "$RUNS/hp_edges.tsv" \
    --sweep-root "$RUNS/hp1_rex_noisefloor" \
    --arms nowater \
    --rex false,true \
    --num-lambdas 11,16 \
    --replicates "$REPLICATES_FEP" \
    --batch 4 \
    $([ "$DRY_RUN" = 1 ] && echo "--dry-run") \
    "${SLURM_EXTRA[@]}"

  echo "  [Stage 3b — Fresh-Solvation Control Manifest (True No-GCMC-Waters Baseline)]:"
  echo "    python $PIPE/make_fep_manifest.py --bound-frame preparation --edges $RUNS/hp_edges_ids.tsv --output $RUNS/hp_edges_fresh_solv.tsv"
fi

if [[ "$STAGE" == "b4-fep-full52" || "$STAGE" == "all" ]]; then
  echo
  echo "--- [Stage B4] Full 52-Edge EV-A71 Rowan Network x 3 REX Replicates vs Rowan MD & Expt pKD (CC-10) ---"
  # Arm 1: Loch-equilibrated bound medoid waters + H-REX
  CSBRT_SYNC=0 run_or_print bash "$REPO_ROOT/docs/submit_rex_replicates.sh" \
    --manifest "$RUNS/fep_manifest.tsv" \
    --run-prefix "rex-lochwaters-rep" \
    --replicates "$REPLICATES_FEP" \
    --batch "$BATCH" \
    $([ "$DRY_RUN" = 1 ] && echo "--dry-run") \
    "${SLURM_EXTRA[@]}"

  # Arm 2: Fresh tLEaP solvation control (--bound-frame preparation) + H-REX
  CSBRT_SYNC=0 run_or_print bash "$REPO_ROOT/docs/submit_rex_replicates.sh" \
    --manifest "$RUNS/fep_manifest_fresh_solv.tsv" \
    --run-prefix "rex-freshsolv-rep" \
    --replicates "$REPLICATES_FEP" \
    --batch "$BATCH" \
    $([ "$DRY_RUN" = 1 ] && echo "--dry-run") \
    "${SLURM_EXTRA[@]}"
fi
