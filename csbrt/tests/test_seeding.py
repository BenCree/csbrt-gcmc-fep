"""Two-sided unit tests for deterministic seeding and seed-ledger verification."""

from __future__ import annotations

import json
from pathlib import Path
import sys

import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src" / "csbrt"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from seeding import (  # noqa: E402
    Ledger,
    MAX_SEED,
    derive_loch_seed,
    derive_seed,
    install,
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


def test_install_and_verify_seed_ledger_accepts_valid_and_rejects_bad(tmp_path: Path):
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

    summary = verify_seed_ledger(ledger_path, expected_windows=3)
    assert summary["contexts"] == 3
    assert summary["seeded_lambda_values"] == 3
    assert summary["velocity_reseeds"] == 3

    with pytest.raises(RuntimeError):
        verify_seed_ledger(ledger_path, expected_windows=4)

    bad_ledger = tmp_path / "bad_ledger.jsonl"
    rows = [json.loads(line) for line in ledger_path.read_text().splitlines()]
    rows[0]["match"] = False
    bad_ledger.write_text("\n".join(json.dumps(r) for r in rows) + "\n")
    with pytest.raises(RuntimeError):
        verify_seed_ledger(bad_ledger, expected_windows=3)
