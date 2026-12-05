#!/usr/bin/env bash
# Launch the ClaimCheck Known Water-Network Benchmark Suite via mamba.
#
# Profiles:
#   workstation      Full GPU benchmark on CUDA (6 seeds x 500 Loch GCMC cycles + 1 ns/seed
#                    for 5PTI, 2VB1, and 1MUP + 5 ns Newtonian residence-time MD; default)
#   quick            Fast GPU smoke verification (3 seeds x 60 Loch GCMC cycles; ~5-8 min on GPU)
#   static-preflight CPU-instantaneous benchmark of BM-01 (EV-A71 x7259a 2,500 Loch frames),
#                    BM-02 (CRY1 7DLI dual-pocket repair & NPT network), and BM-03 (Ross 2017 GCI)
#
# Usage:
#   bash benchmarks/run_workstation_benchmarks.sh [--env csbrt] [--profile workstation|quick|static-preflight] [--work-dir PATH]

set -euo pipefail

ENV_NAME="csbrt"
PROFILE="workstation"
WORK_DIR="${HOME}/csbrt_water_benchmarks"

while [ $# -gt 0 ]; do
    case "$1" in
        --env) ENV_NAME="$2"; shift 2 ;;
        --profile) PROFILE="$2"; shift 2 ;;
        --work-dir) WORK_DIR="$2"; shift 2 ;;
        -h|--help)
            sed -n '2,14p' "${BASH_SOURCE[0]}"
            exit 0
            ;;
        *)
            echo "Unknown argument: $1" >&2
            exit 1
            ;;
    esac
done

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$HERE/.." && pwd)"

if command -v mamba >/dev/null 2>&1; then
    MAMBA_BIN="$(command -v mamba)"
elif [ -x "$HOME/miniforge3/bin/mamba" ]; then
    MAMBA_BIN="$HOME/miniforge3/bin/mamba"
else
    echo "ERROR: mamba not found. Run 'bash benchmarks/setup_workstation.sh' first." >&2
    exit 1
fi

echo "=================================================================="
echo " ClaimCheck Known Water-Network Benchmarks"
echo " Profile:  $PROFILE"
echo " Mamba:    $MAMBA_BIN (env: $ENV_NAME)"
echo " Scratch:  $WORK_DIR"
echo " Reports:  $REPO_ROOT/docs/benchmarks"
echo "=================================================================="

"$MAMBA_BIN" run -n "$ENV_NAME" python "$HERE/run_known_water_network_benchmarks.py" \
    --profile "$PROFILE" \
    --work-dir "$WORK_DIR" \
    --report-dir "$REPO_ROOT/docs/benchmarks"
