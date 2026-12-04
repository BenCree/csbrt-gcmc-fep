"""Two-sided tests for ring-breaking SOMD2 config defaults in run_fep_leg."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src" / "csbrt"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))


def _load_run_fep_leg():
    spec = importlib.util.spec_from_file_location("run_fep_leg", SRC_DIR / "run_fep_leg.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


RFL = _load_run_fep_leg()


def test_apply_ring_breaking_defaults_hardens_numerics() -> None:
    base = {
        "runtime": "250 ps",
        "timestep": "4 fs",
        "hmr": True,
        "h_mass_factor": 1.5,
        "perturbable_constraint": "h_bonds_not_heavy_perturbed",
        "equilibration_time": "50 ps",
    }
    out = RFL.apply_ring_breaking_defaults(base)
    assert out["timestep"] == "2 fs"
    assert out["hmr"] is False
    assert out["h_mass_factor"] == 1.0
    assert out["perturbable_constraint"] == "none"
    assert out["equilibration_timestep"] == "1 fs"
    assert out["equilibration_constraints"] is False
    assert out["equilibration_time"] == "100 ps"
    # Base mapping is not mutated in place.
    assert base["timestep"] == "4 fs"
    assert base["hmr"] is True


def test_apply_ring_breaking_defaults_doubles_longer_equil_and_rejects_invalid() -> None:
    out = RFL.apply_ring_breaking_defaults({"equilibration_time": "100 ps"})
    assert out["equilibration_time"] == "200 ps"

    with pytest.raises(ValueError, match="YAML mapping"):
        RFL.apply_ring_breaking_defaults(["not", "a", "dict"])  # type: ignore[arg-type]
