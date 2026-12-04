"""Interpreter startup hook that activates csbrt's deterministic OpenMM seeding."""

from __future__ import annotations

from pathlib import Path
import sys

_CSBRT_DIR = str(Path(__file__).resolve().parents[1])
if _CSBRT_DIR not in sys.path:
    sys.path.insert(0, _CSBRT_DIR)

from seeding import activate_from_env  # noqa: E402

activate_from_env()
