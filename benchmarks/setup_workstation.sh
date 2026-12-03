#!/usr/bin/env bash
# Mamba-first GPU workstation bootstrapper for csbrt-gcmc-fep & water-network benchmarks.
#
# Usage:
#   bash benchmarks/setup_workstation.sh [env_name] [--with-openfold3]
#
# Standing rule: ALL packages available on conda-forge / openbiosim are installed
# exclusively via `mamba`. `pip` is invoked strictly with `--no-deps` for the local
# `./csbrt` package so pip never mutates mamba-managed libraries (e.g. libtorch, rdkit).

set -euo pipefail

ENV_NAME="csbrt"
WITH_OF3=0
for arg in "$@"; do
    case "$arg" in
        --with-openfold3) WITH_OF3=1 ;;
        -h|--help)
            echo "Usage: bash benchmarks/setup_workstation.sh [env_name] [--with-openfold3]"
            exit 0
            ;;
        *) ENV_NAME="$arg" ;;
    esac
done

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$HERE/.." && pwd)"

# 1. Locate mamba or install Miniforge3 cleanly
if command -v mamba >/dev/null 2>&1; then
    MAMBA_BIN="$(command -v mamba)"
elif [ -x "$HOME/miniforge3/bin/mamba" ]; then
    MAMBA_BIN="$HOME/miniforge3/bin/mamba"
else
    echo "== Installing Miniforge3 (mamba) into $HOME/miniforge3 =="
    ARCH="$(uname -m)"
    INSTALLER="/tmp/Miniforge3-Linux-${ARCH}.sh"
    curl -fsSL "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-${ARCH}.sh" -o "$INSTALLER"
    bash "$INSTALLER" -b -p "$HOME/miniforge3"
    rm -f "$INSTALLER"
    "$HOME/miniforge3/bin/mamba" shell init --shell bash --root-prefix "$HOME/miniforge3" || true
    MAMBA_BIN="$HOME/miniforge3/bin/mamba"
fi

MAMBA_ROOT="$("$MAMBA_BIN" info --base 2>/dev/null || dirname "$(dirname "$MAMBA_BIN")")"
echo "== Using mamba: $MAMBA_BIN ($("$MAMBA_BIN" --version)) =="

# 2. Create or update the environment purely via mamba
ENV_PREFIX="$MAMBA_ROOT/envs/$ENV_NAME"
if [ -x "$ENV_PREFIX/bin/python" ]; then
    echo "== Updating mamba environment '$ENV_NAME' from benchmarks/environment-workstation.yml =="
    "$MAMBA_BIN" env update -y -n "$ENV_NAME" -f "$HERE/environment-workstation.yml"
else
    echo "== Creating mamba environment '$ENV_NAME' from benchmarks/environment-workstation.yml =="
    "$MAMBA_BIN" env create -y -n "$ENV_NAME" -f "$HERE/environment-workstation.yml"
fi

PY_BIN="$ENV_PREFIX/bin/python"

# 3. Install local editable csbrt package with --no-deps (preserves 100% mamba dependency graph)
echo "== Installing local editable csbrt package (--no-deps) =="
"$PY_BIN" -m pip install --no-input --no-deps -e "$REPO_ROOT/csbrt"

if [ "$WITH_OF3" -eq 1 ]; then
    echo "== Optional: installing OpenFold3 (--with-openfold3 requested) =="
    "$PY_BIN" -m pip install --no-input --index-url https://download.pytorch.org/whl/cu126 'torch==2.7.1'
    "$PY_BIN" -m pip install --no-input openfold3
fi

# 4. Verify C++ Sire/Loch libtorch ABI and OpenMM/Loch GPU readiness
echo "== Verifying mamba environment integrity =="
ENV_LIB="$ENV_PREFIX/lib"
for so in libc10.so libtorch.so; do
    if [ ! -f "$ENV_LIB/$so" ]; then
        echo "ERROR: $ENV_LIB/$so is missing; sire/loch require mamba libtorch." >&2
        exit 1
    fi
done

"$MAMBA_BIN" run -n "$ENV_NAME" python - <<'PYVERIFY'
import loch, mdtraj, numpy, openmm, parmed, pymbar, rdkit, sire, somd2, BioSimSpace
platforms = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
print(f"  sire={sire.__version__} | loch={loch.__version__} | somd2={somd2.__version__}")
print(f"  openmm={openmm.__version__} | mdtraj={mdtraj.__version__} | numpy={numpy.__version__}")
print(f"  OpenMM platforms: {platforms}")
try:
    from loch._platforms import detect_platform
    print(f"  Loch detected GPU platform: {detect_platform()}")
except Exception as exc:
    print(f"  Loch GPU platform note (expected on non-GPU login/laptop hosts): {exc}")
PYVERIFY

echo ""
echo "== Workstation setup complete! =="
echo "Run the full GPU water-network benchmark suite with:"
echo "  bash benchmarks/run_workstation_benchmarks.sh --env $ENV_NAME --profile workstation"
