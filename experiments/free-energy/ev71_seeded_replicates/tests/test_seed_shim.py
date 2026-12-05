"""The seed shim: derived seeds are deterministic and distinct, are applied to a
real OpenMM integrator and barostat, are read back, and fix the random stream.

Runs on the Reference platform, so trajectories from one seed are bitwise equal
here; the CUDA platform does not promise that and nothing here claims it does.
"""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

openmm = pytest.importorskip("openmm")
from openmm import unit  # noqa: E402

SHIM = Path(__file__).resolve().parents[1] / "cluster" / "shim" / "sitecustomize.py"


def load_shim(monkeypatch):
    monkeypatch.delenv("FEP_SEED", raising=False)
    spec = importlib.util.spec_from_file_location("seed_shim_under_test", SHIM)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def make_system():
    system = openmm.System()
    system.setDefaultPeriodicBoxVectors(openmm.Vec3(2, 0, 0), openmm.Vec3(0, 2, 0),
                                        openmm.Vec3(0, 0, 2))
    force = openmm.NonbondedForce()
    force.setNonbondedMethod(openmm.NonbondedForce.CutoffPeriodic)
    force.setCutoffDistance(0.9)
    rng = np.random.default_rng(0)
    positions = []
    for _ in range(8):
        system.addParticle(39.9)
        force.addParticle(0.0, 0.34, 0.99)
        positions.append(openmm.Vec3(*rng.uniform(0.2, 1.8, 3)))
    system.addForce(force)
    system.addForce(openmm.MonteCarloBarostat(1.0 * unit.bar, 300 * unit.kelvin, 5))
    return system, positions


def context_class():
    class FakeSOMMContext(openmm.Context):
        def __init__(self, system=None, integrator=None, platform=None, metadata=None,
                     map=None):
            super().__init__(system, integrator, platform)

    return FakeSOMMContext


def build(shim, cls, ledger_path, base, lam=0.3, leg="bound"):
    ledger = shim.Ledger(str(ledger_path), base, leg)
    shim.install(cls, ledger, lambda_reader=lambda m: m)
    system, positions = make_system()
    integrator = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond,
                                                 0.002 * unit.picoseconds)
    platform = openmm.Platform.getPlatformByName("Reference")
    context = cls(system=system, integrator=integrator, platform=platform, map=lam)
    context.setPositions(positions)
    return context


def ledger_rows(path):
    return [json.loads(line) for line in Path(path).read_text().splitlines() if line]


def test_derive_seed_is_deterministic_distinct_and_never_zero(monkeypatch):
    shim = load_shim(monkeypatch)
    a = shim.derive_seed(17, "bound", 0.3, 0, "integrator")
    assert a == shim.derive_seed(17, "bound", 0.3, 0, "integrator")
    others = {
        shim.derive_seed(18, "bound", 0.3, 0, "integrator"),
        shim.derive_seed(17, "free", 0.3, 0, "integrator"),
        shim.derive_seed(17, "bound", 0.4, 0, "integrator"),
        shim.derive_seed(17, "bound", 0.3, 1, "integrator"),
        shim.derive_seed(17, "bound", 0.3, 0, "force"),
    }
    assert a not in others and len(others) == 5
    seeds = [shim.derive_seed(b, "bound", 0.0, 0, "integrator") for b in range(1, 2000)]
    assert min(seeds) >= 1 and max(seeds) <= 2147483647


def test_base_seed_zero_is_refused(monkeypatch):
    shim = load_shim(monkeypatch)
    with pytest.raises(ValueError):
        shim.derive_seed(0, "bound", 0.0, 0, "integrator")


def test_unseeded_openmm_default_is_zero():
    """The defect the shim exists for: an integrator built as Sire builds it
    carries seed 0, which OpenMM replaces with an unrecorded seed."""
    integrator = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond,
                                                 0.002 * unit.picoseconds)
    assert integrator.getRandomNumberSeed() == 0
    assert openmm.MonteCarloBarostat(1.0 * unit.bar, 300 * unit.kelvin).getRandomNumberSeed() == 0


def test_seeds_are_applied_and_read_back(monkeypatch, tmp_path):
    shim = load_shim(monkeypatch)
    ledger = tmp_path / "seed_ledger.jsonl"
    context = build(shim, context_class(), ledger, base=12345)
    rows = ledger_rows(ledger)
    assert len(rows) == 1 and rows[0]["match"] is True
    expected = shim.derive_seed(12345, "bound", 0.3, 0, "integrator")
    assert rows[0]["readback"]["integrator"] == expected
    assert context.getIntegrator().getRandomNumberSeed() == expected
    barostat = [k for k in rows[0]["readback"] if "MonteCarloBarostat" in k]
    assert len(barostat) == 1 and rows[0]["readback"][barostat[0]] != 0


def test_same_seed_same_stream_different_seed_different_stream(monkeypatch, tmp_path):
    shim = load_shim(monkeypatch)
    finals = []
    for name, base in (("a", 777), ("b", 777), ("c", 778)):
        context = build(shim, context_class(), tmp_path / f"{name}.jsonl", base=base)
        context.setVelocitiesToTemperature(300 * unit.kelvin)
        context.getIntegrator().step(50)
        state = context.getState(getPositions=True)
        finals.append(np.asarray(state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)))
    assert np.array_equal(finals[0], finals[1])
    assert not np.array_equal(finals[0], finals[2])
    velocity_rows = [r for r in ledger_rows(tmp_path / "a.jsonl") if r["event"] == "velocities"]
    assert len(velocity_rows) == 1


def test_restart_continues_the_ordinal(monkeypatch, tmp_path):
    shim = load_shim(monkeypatch)
    ledger = tmp_path / "seed_ledger.jsonl"
    build(shim, context_class(), ledger, base=99)
    # A new process (a restart) starts a new Ledger object on the same file.
    build(shim, context_class(), ledger, base=99)
    rows = [r for r in ledger_rows(ledger) if r["event"] == "context"]
    assert [r["ordinal"] for r in rows] == [0, 1]
    assert rows[0]["readback"]["integrator"] != rows[1]["readback"]["integrator"]


def test_mismatch_is_recorded_not_hidden(monkeypatch, tmp_path):
    """Failing twin: a context whose integrator is not the one seeded."""
    shim = load_shim(monkeypatch)

    class Swapping(openmm.Context):
        def __init__(self, system=None, integrator=None, platform=None, metadata=None,
                     map=None):
            fresh = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond,
                                                    0.002 * unit.picoseconds)
            super().__init__(system, fresh, platform)
            self._kept = fresh

    ledger = tmp_path / "seed_ledger.jsonl"
    build(shim, Swapping, ledger, base=5)
    rows = ledger_rows(ledger)
    assert rows[0]["match"] is False
    assert rows[0]["readback"]["integrator"] == 0


def test_hook_patches_the_real_sire_class(tmp_path):
    """In an environment that has Sire, the import hook must wrap SOMMContext.
    Skipped where Sire is absent (paros); run on thira in automated-fep."""
    if importlib.util.find_spec("sire") is None:
        pytest.skip("sire not installed here")
    import os
    import subprocess
    import sys

    env = dict(os.environ, FEP_SEED="7", FEP_SEED_LEG="bound",
               FEP_SEED_LEDGER=str(tmp_path / "l.jsonl"),
               PYTHONPATH=str(SHIM.parent))
    code = ("import sire.legacy.Convert._sommcontext as m; "
            "print(getattr(m.SOMMContext, '_fep_seed_installed', False))")
    out = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True,
                         text=True, timeout=300)
    assert out.stdout.strip().splitlines()[-1] == "True", out.stderr[-2000:]


def test_inactive_without_fep_seed(monkeypatch):
    shim = load_shim(monkeypatch)
    assert not any(type(f).__name__ == "_Finder" for f in __import__("sys").meta_path
                   if f.__class__.__module__ == shim.__name__)
