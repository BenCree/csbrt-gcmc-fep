#!/usr/bin/env bash
# Check the OpenFE FEP env on a GPU compute node before submitting a network.
# Must run on a GPU node (srun/sbatch), NOT the login node:
#
#   srun --gres=gpu:1 --time=00:20:00 scripts/preflight_fep.sh \
#        runs/fep-runs/x6738a_to_x7024a/setup/solvent_transformation.json
#
# Check 3 (OpenMM CUDA context) fails quickly if the env CUDA build is newer
# than the node driver (CUDA_ERROR_UNSUPPORTED_PTX_VERSION). Check 4 runs
# run_fep_leg.py --dry-run on a prepared Transformation JSON.
set -eo pipefail
PIPE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FEP_ENV="${FEP_ENV:-openfe2}"
MAX_CUDA="${MAX_CUDA:-12.8}"
TX_JSON="${1:-}"
set +u
eval "$("$HOME/miniforge3/bin/mamba" shell hook --shell bash)"
mamba activate "$FEP_ENV"
set -u

echo "== 1. node GPU + driver =="
nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
nvidia-smi | grep -oE 'CUDA Version: [0-9.]+' || true

echo "== 2. env CUDA build (must be <= driver CUDA) =="
mamba list -n "$FEP_ENV" 2>/dev/null | grep -iE 'cuda-version|^openmm |^openfe ' || true

cv="$(mamba list -n "$FEP_ENV" 2>/dev/null | awk '$1=="cuda-version"{v=$2} END{print v}')"
if [[ -n "$cv" ]]; then
  highest="$(printf '%s\n%s\n' "$cv" "$MAX_CUDA" | sort -V | tail -1)"
  if [[ "$cv" != "$MAX_CUDA" && "$highest" == "$cv" ]]; then
    echo "ENV CHECK FAIL: env cuda-version=$cv > $MAX_CUDA; cluster driver caps at $MAX_CUDA." >&2
    exit 1
  fi
  echo "   env cuda-version=$cv (<= $MAX_CUDA) OK"
fi

echo "== 3. OpenMM CUDA context + kernel =="
python - <<'PY'
import openfe, gufe, openmm as mm, openmm.unit as u
s = mm.System(); s.addParticle(1.0)
nb = mm.NonbondedForce(); nb.addParticle(0.0, 0.1, 0.0); s.addForce(nb)
ctx = mm.Context(s, mm.VerletIntegrator(1.0 * u.femtosecond),
                 mm.Platform.getPlatformByName("CUDA"))
ctx.setPositions([[0, 0, 0]])
ctx.getState(getEnergy=True)
print("   OK: openfe", openfe.__version__, "CUDA context ran on", ctx.getPlatform().getName())
PY

if [[ -z "$TX_JSON" ]]; then
  echo "== 4. skipped (no transformation JSON given) =="
  echo "READY: CUDA context and OpenFE env are compatible."
  exit 0
fi

echo "== 4. OpenFE HybridTopologySetupUnit dry-run on $TX_JSON =="
out="$(mktemp -d)"
python -u "$PIPE/run_fep_leg.py" --transformation "$TX_JSON" \
  --output-dir "$out" --leg free --platform CUDA --dry-run
test -s "$out/dry_run_summary.json" || { echo "CHECK FAIL: missing dry_run_summary.json" >&2; exit 1; }
echo "PASS: OpenFE Transformation dry-run succeeded in $out."
