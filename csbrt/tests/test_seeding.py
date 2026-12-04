"""Two-sided unit tests for deterministic OpenMM seeding and seed-ledger verification."""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys

import openmm
import openmm.unit as omm_unit
import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src" / "csbrt"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from seeding import (  # noqa: E402
    Ledger,
    MAX_SEED,
    activate_from_env,
    derive_loch_seed,
    derive_seed,
    install,
    install_openmm,
    verify_seed_ledger,
)


def test_derive_seed_is_deterministic_positive_and_collision_free():
    s1 = derive_seed(20260714, "bound", 0.0, 0, "integrator")
    s1_repeat = derive_seed(20260714, "bound", 0.0, 0, "integrator")
    assert s1 == s1_repeat
    assert 1 <= s1 <= MAX_SEED

    derived = {
        derive_seed(20260714, leg, lam, ordinal, role)
        for leg in ("bound", "free")
        for lam in (0.0, 0.1, 0.5, 1.0)
        for ordinal in (0, 1)
        for role in ("integrator", "force", "velocities")
    }
    assert len(derived) == 2 * 4 * 2 * 3


def test_derive_loch_seed_separates_replicates_and_stages():
    seeds = {
        derive_loch_seed(20260714, stage, replicate=rep)
        for stage in ("equilibrate", "production")
        for rep in (1, 2, 3, 4)
    }
    assert len(seeds) == 8
    assert all(1 <= s <= MAX_SEED for s in seeds)


def test_derive_seed_rejects_invalid_inputs():
    with pytest.raises(ValueError):
        derive_seed(0, "bound", 0.0, 0, "integrator")
    with pytest.raises(ValueError):
        derive_seed(123, "unknown_leg", 0.0, 0, "integrator")
    with pytest.raises(ValueError):
        derive_seed(123, "bound", 0.0, 0, "unknown_role")
    with pytest.raises(ValueError):
        derive_loch_seed(123, "equilibrate", replicate=0)


class _FakeRNGHolder:
    def __init__(self) -> None:
        self._seed = 0

    def setRandomNumberSeed(self, seed: int) -> None:
        self._seed = int(seed)

    def getRandomNumberSeed(self) -> int:
        return self._seed


class _FakeSystem:
    def __init__(self, forces: list[_FakeRNGHolder]) -> None:
        self._forces = forces

    def getNumForces(self) -> int:
        return len(self._forces)

    def getForce(self, idx: int) -> _FakeRNGHolder:
        return self._forces[idx]


class _FakeSOMMContext:
    def __init__(self, system=None, integrator=None, platform=None, metadata=None, map=None) -> None:
        self._system = system
        self._integrator = integrator
        self.vel_seeds: list[int] = []

    def getIntegrator(self):
        return self._integrator

    def getSystem(self):
        return self._system

    def setVelocitiesToTemperature(self, temperature, seed=None) -> None:
        self.vel_seeds.append(int(seed or 0))


def test_install_and_verify_seed_ledger_per_window_accepts_valid_and_rejects_bad(tmp_path: Path):
    ledger_path = tmp_path / "seed_ledger.jsonl"
    ledger = Ledger(ledger_path, base=42, leg="bound")
    install(_FakeSOMMContext, ledger, lambda_reader=lambda m: float(m["lambda"]))

    for lam in (0.0, 0.5, 1.0):
        ctx = _FakeSOMMContext(
            system=_FakeSystem([_FakeRNGHolder()]),
            integrator=_FakeRNGHolder(),
            map={"lambda": lam},
        )
        ctx.setVelocitiesToTemperature(300.0)
        assert ctx.vel_seeds[-1] > 0

    summary = verify_seed_ledger(ledger_path, expected_windows=3, multiplexed_contexts=False)
    assert summary["contexts"] == 3
    assert summary["seeded_lambda_values"] == 3
    assert summary["velocity_reseeds"] == 3

    with pytest.raises(RuntimeError):
        verify_seed_ledger(ledger_path, expected_windows=4, multiplexed_contexts=False)

    bad_ledger = tmp_path / "bad_ledger.jsonl"
    rows = [json.loads(line) for line in ledger_path.read_text().splitlines()]
    rows[0]["match"] = False
    bad_ledger.write_text("\n".join(json.dumps(r) for r in rows) + "\n")
    with pytest.raises(RuntimeError):
        verify_seed_ledger(bad_ledger, expected_windows=3, multiplexed_contexts=False)


def _simple_openmm_system(*, with_barostat: bool = False) -> openmm.System:
    sys_mm = openmm.System()
    sys_mm.addParticle(12.0 * omm_unit.amu)
    sys_mm.addParticle(16.0 * omm_unit.amu)
    sys_mm.setDefaultPeriodicBoxVectors(
        openmm.Vec3(3.0, 0.0, 0.0) * omm_unit.nanometer,
        openmm.Vec3(0.0, 3.0, 0.0) * omm_unit.nanometer,
        openmm.Vec3(0.0, 0.0, 3.0) * omm_unit.nanometer,
    )
    nb = openmm.NonbondedForce()
    nb.setNonbondedMethod(openmm.NonbondedForce.CutoffPeriodic)
    nb.addParticle(0.1, 0.3, 0.1)
    nb.addParticle(-0.1, 0.3, 0.1)
    sys_mm.addForce(nb)
    if with_barostat:
        sys_mm.addForce(
            openmm.MonteCarloBarostat(1.0 * omm_unit.bar, 298.15 * omm_unit.kelvin, 25)
        )
    return sys_mm


def test_openmm_context_seeding_and_multiplexed_ledger(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    ledger_path = tmp_path / "openmm_ledger.jsonl"
    monkeypatch.setenv("FEP_SEED", "777")
    monkeypatch.setenv("FEP_SEED_LEG", "free")
    monkeypatch.setenv("FEP_SEED_LEDGER", str(ledger_path))

    # Avoid mutating process-wide Context across unrelated tests by saving & restoring.
    orig_init = openmm.openmm.Context.__init__
    orig_vel = openmm.openmm.Context.setVelocitiesToTemperature
    orig_flag = getattr(openmm.openmm.Context, "_fep_openmm_seed_installed", False)
    try:
        assert activate_from_env() is True
        install_openmm(Ledger(ledger_path, base=777, leg="free"))

        ref = openmm.Platform.getPlatformByName("Reference")
        sys_stoc = _simple_openmm_system(with_barostat=True)
        integ_stoc = openmm.LangevinMiddleIntegrator(
            298.15 * omm_unit.kelvin, 1.0 / omm_unit.picosecond, 2.0 * omm_unit.femtosecond
        )
        ctx1 = openmm.Context(sys_stoc, integ_stoc, ref)
        ctx1.setPositions([[0.0, 0.0, 0.0], [0.2, 0.0, 0.0]] * omm_unit.nanometer)
        ctx1.setVelocitiesToTemperature(298.15 * omm_unit.kelvin)

        sys_det = _simple_openmm_system(with_barostat=False)
        integ_det = openmm.VerletIntegrator(1.0 * omm_unit.femtosecond)
        ctx2 = openmm.Context(sys_det, integ_det, ref)
        ctx2.setPositions([[0.0, 0.0, 0.0], [0.2, 0.0, 0.0]] * omm_unit.nanometer)

        # OpenMM CUDA/OpenCL share one RNG across AndersenThermostat, MonteCarloBarostat,
        # and CustomIntegrator inside a single Context; all must receive the same context seed.
        sys_multi = _simple_openmm_system(with_barostat=True)
        sys_multi.addForce(openmm.AndersenThermostat(298.15 * omm_unit.kelvin, 1.0 / omm_unit.picosecond))
        integ_custom = openmm.CustomIntegrator(0.002)
        integ_custom.addComputePerDof("v", "v + 0.0 * gaussian")
        ctx3 = openmm.Context(sys_multi, integ_custom, ref)
        ctx3.setPositions([[0.0, 0.0, 0.0], [0.2, 0.0, 0.0]] * omm_unit.nanometer)

        del ctx1, ctx2, ctx3

        summary = verify_seed_ledger(ledger_path, expected_windows=11, multiplexed_contexts=True)
        assert summary["contexts"] == 3
        assert summary["host_rng_seeded"] == 1
        assert summary["velocity_reseeds"] == 1

        rows = [json.loads(line) for line in ledger_path.read_text().splitlines() if line.strip()]
        ctx_rows = [r for r in rows if r["event"] == "context"]
        assert ctx_rows[0]["stochastic"] is True
        assert ctx_rows[0]["match"] is True
        assert ctx_rows[0]["readback"]["integrator"] > 0
        assert any(k.endswith("MonteCarloBarostat") for k in ctx_rows[0]["readback"])
        assert ctx_rows[1]["stochastic"] is False
        assert ctx_rows[1]["match"] is True
        assert ctx_rows[1]["requested"] == {}
        assert ctx_rows[2]["stochastic"] is True
        assert ctx_rows[2]["match"] is True
        assert len(set(ctx_rows[2]["readback"].values())) == 1
        assert ctx_rows[2]["readback"]["integrator"] > 0

        # Negative fixture: missing host_rng fails multiplexed verification.
        no_host = tmp_path / "no_host.jsonl"
        no_host.write_text(
            "\n".join(json.dumps(r) for r in rows if r["event"] != "host_rng") + "\n"
        )
        with pytest.raises(RuntimeError, match="host_rng"):
            verify_seed_ledger(no_host, multiplexed_contexts=True)

        # Negative fixture: only non-stochastic context fails stochastic integrator check.
        det_only = tmp_path / "det_only.jsonl"
        det_only.write_text(
            "\n".join(
                json.dumps(r)
                for r in rows
                if r["event"] == "host_rng" or (r["event"] == "context" and not r["stochastic"])
            )
            + "\n"
        )
        with pytest.raises(RuntimeError, match="integrator seed > 0"):
            verify_seed_ledger(det_only, multiplexed_contexts=True)
    finally:
        openmm.openmm.Context.__init__ = orig_init
        openmm.openmm.Context.setVelocitiesToTemperature = orig_vel
        openmm.openmm.Context._fep_openmm_seed_installed = orig_flag


def test_seed_shim_subprocess_sitecustomize_hooks_openmm(tmp_path: Path):
    import random
    import subprocess
    import numpy as np

    if os.environ.get("CSBRT_TEST_SHIM_CHILD") == "1":
        ref = openmm.Platform.getPlatformByName("Reference")
        sys_stoc = _simple_openmm_system(with_barostat=True)
        integ = openmm.LangevinMiddleIntegrator(
            298.15 * omm_unit.kelvin, 1.0 / omm_unit.picosecond, 2.0 * omm_unit.femtosecond
        )
        ctx = openmm.Context(sys_stoc, integ, ref)
        ctx.setPositions([[0.0, 0.0, 0.0], [0.2, 0.0, 0.0]] * omm_unit.nanometer)
        ctx.setVelocitiesToTemperature(298.15 * omm_unit.kelvin)
        # Ensure host RNGs were deterministically seeded.
        assert random.random() >= 0.0
        assert float(np.random.random()) >= 0.0
        del ctx
        return

    shim_dir = SRC_DIR / "seed_shim"
    assert (shim_dir / "sitecustomize.py").is_file()
    ledger_path = tmp_path / "child_ledger.jsonl"
    env = os.environ.copy()
    existing = env.get("PYTHONPATH")
    env["PYTHONPATH"] = str(shim_dir) + (os.pathsep + existing if existing else "")
    env["FEP_SEED"] = "12345"
    env["FEP_SEED_LEG"] = "bound"
    env["FEP_SEED_LEDGER"] = str(ledger_path)
    env["CSBRT_TEST_SHIM_CHILD"] = "1"

    subprocess.run(
        [
            sys.executable,
            "-m",
            "pytest",
            "-q",
            str(Path(__file__).resolve()),
            "-k",
            "test_seed_shim_subprocess_sitecustomize_hooks_openmm",
        ],
        check=True,
        env=env,
    )
    summary = verify_seed_ledger(ledger_path, expected_windows=11, multiplexed_contexts=True)
    assert summary["contexts"] >= 1
    assert summary["host_rng_seeded"] == 1
    assert summary["velocity_reseeds"] >= 1
