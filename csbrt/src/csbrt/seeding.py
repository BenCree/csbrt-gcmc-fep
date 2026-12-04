"""Deterministic RNG seed derivation and OpenMM/SOMD2/Loch seed ledger helpers.

SOMD2 2026.1.0 exposes no random-seed option of its own, and Sire builds the
OpenMM LangevinMiddleIntegrator and MonteCarloBarostat with default seed 0
("choose one when the Context is created"). This module provides:

* ``derive_seed``: deterministic 31-bit positive integer seeds from
  ``(base_seed, leg, lambda_value, ordinal, role, index)`` via
  ``numpy.random.SeedSequence``.
* ``derive_loch_seed``: deterministic 31-bit positive integer seeds for Loch
  GCMC equilibration and production stages across replicates.
* ``Ledger`` and ``install``: wrap ``sire.legacy.Convert._sommcontext.SOMMContext``
  before OpenMM Context construction so every integrator, stochastic force, and
  velocity assignment receives a derived seed and records read-back values into
  ``seed_ledger.jsonl``.
* ``verify_seed_ledger``: validate that every expected lambda window recorded a
  non-zero integrator seed whose read-back matches the requested seed.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
from typing import Any

MAX_SEED = 2147483647  # OpenMM C int max; 0 means unseeded so seeds are in [1, MAX_SEED]
LEG_CODES = {
    "bound": 1,
    "free": 2,
    "loch": 3,
    "equilibrate": 4,
    "production": 5,
}
ROLE_CODES = {
    "integrator": 1,
    "force": 2,
    "velocities": 3,
    "gcmc": 4,
}
TARGET_MODULE = "sire.legacy.Convert._sommcontext"


def derive_seed(
    base: int,
    leg: str,
    lambda_value: float = 0.0,
    ordinal: int = 0,
    role: str = "integrator",
    index: int = 0,
) -> int:
    """Return a deterministic seed in ``[1, 2147483647]`` from a base seed.

    Uses ``numpy.random.SeedSequence`` so neighbouring lambdas, replicates, and
    ordinals map to independent seed streams.
    """
    import numpy as np

    if int(base) < 1:
        raise ValueError("base seed must be a positive integer; 0 means unseeded")
    if leg not in LEG_CODES:
        raise ValueError(f"Unsupported seed leg {leg!r}; expected one of {sorted(LEG_CODES)}")
    if role not in ROLE_CODES:
        raise ValueError(f"Unsupported seed role {role!r}; expected one of {sorted(ROLE_CODES)}")
    words = [
        int(base),
        LEG_CODES[leg],
        int(round(float(lambda_value) * 1_000_000)) + 1_000_000,
        int(ordinal),
        ROLE_CODES[role],
        int(index),
    ]
    state = np.random.SeedSequence(words).generate_state(1, dtype=np.uint32)[0]
    return int(state) % (MAX_SEED - 1) + 1


def derive_loch_seed(base: int, stage: str, replicate: int = 1, offset: int = 0) -> int:
    """Derive a deterministic Loch GCMC / MD seed for a stage and replicate."""
    if int(replicate) < 1:
        raise ValueError("replicate must be a positive integer")
    if stage not in {"equilibrate", "production", "loch"}:
        raise ValueError(f"Unsupported Loch stage {stage!r}")
    return derive_seed(
        base=int(base),
        leg=stage,
        lambda_value=0.0,
        ordinal=int(replicate) - 1,
        role="gcmc",
        index=int(offset),
    )


def _lambda_from_map(map_value: Any) -> float:
    """Extract the lambda value Sire passes to SOMMContext."""
    try:
        from sire.base import create_map

        mapping = create_map(map_value)
        for key in ("lambda", "lambda_value"):
            if mapping.specified(key):
                return float(mapping[key].value().as_double())
    except Exception:  # noqa: BLE001 - missing lambda is recorded as -1.0
        return -1.0
    return 0.0


class Ledger:
    """Append-only JSON-lines record of every OpenMM seed set and read back."""

    def __init__(self, path: str | Path, base: int, leg: str):
        self.path = str(path)
        self.base = int(base)
        self.leg = leg
        self._counts: dict[str, int] = {}

    def _key(self, lambda_value: float) -> str:
        return f"{float(lambda_value):.6f}"

    def next_ordinal(self, lambda_value: float) -> int:
        key = self._key(lambda_value)
        if key not in self._counts:
            prior = 0
            if os.path.isfile(self.path):
                with open(self.path) as handle:
                    for line in handle:
                        try:
                            row = json.loads(line)
                        except ValueError:
                            continue
                        if row.get("event") == "context" and row.get("lambda") == key:
                            prior += 1
            self._counts[key] = prior
        ordinal = self._counts[key]
        self._counts[key] += 1
        return ordinal

    def write(self, row: dict[str, Any]) -> None:
        record = {"base_seed": self.base, "leg": self.leg, "pid": os.getpid(), **row}
        Path(self.path).parent.mkdir(parents=True, exist_ok=True)
        with open(self.path, "a") as handle:
            handle.write(json.dumps(record, sort_keys=True) + "\n")
            handle.flush()


def install(context_class: Any, ledger: Ledger, lambda_reader=_lambda_from_map) -> None:
    """Wrap ``context_class.__init__`` and ``setVelocitiesToTemperature`` in place."""
    if getattr(context_class, "_fep_seed_installed", False):
        return
    original_init = context_class.__init__
    original_velocities = context_class.setVelocitiesToTemperature

    def seeded_init(self, system=None, integrator=None, platform=None,
                    metadata=None, map=None):
        if system is None or integrator is None:
            return original_init(self, system, integrator, platform, metadata, map)
        lam = lambda_reader(map)
        ordinal = ledger.next_ordinal(lam)
        requested: dict[str, int] = {}
        if hasattr(integrator, "setRandomNumberSeed"):
            seed = derive_seed(ledger.base, ledger.leg, lam, ordinal, "integrator")
            integrator.setRandomNumberSeed(seed)
            requested["integrator"] = seed
        for index in range(system.getNumForces()):
            force = system.getForce(index)
            if hasattr(force, "setRandomNumberSeed"):
                seed = derive_seed(ledger.base, ledger.leg, lam, ordinal, "force", index)
                force.setRandomNumberSeed(seed)
                requested[f"force{index}:{type(force).__name__}"] = seed
        original_init(self, system, integrator, platform, metadata, map)
        readback: dict[str, int] = {}
        held = self.getIntegrator()
        if hasattr(held, "getRandomNumberSeed"):
            readback["integrator"] = int(held.getRandomNumberSeed())
        held_system = self.getSystem()
        for index in range(held_system.getNumForces()):
            force = held_system.getForce(index)
            if hasattr(force, "getRandomNumberSeed"):
                readback[f"force{index}:{type(force).__name__}"] = int(
                    force.getRandomNumberSeed()
                )
        self._fep_seed_lambda = lam
        self._fep_seed_ordinal = ordinal
        ledger.write({
            "event": "context",
            "lambda": ledger._key(lam),
            "ordinal": ordinal,
            "integrator_type": type(integrator).__name__,
            "requested": requested,
            "readback": readback,
            "match": requested == readback and all(value != 0 for value in readback.values()),
        })

    def seeded_velocities(self, temperature, *args, **kwargs):
        if args or "randomSeed" in kwargs:
            return original_velocities(self, temperature, *args, **kwargs)
        lam = getattr(self, "_fep_seed_lambda", -1.0)
        ordinal = getattr(self, "_fep_seed_ordinal", -1)
        count = getattr(self, "_fep_velocity_calls", 0)
        self._fep_velocity_calls = count + 1
        seed = derive_seed(ledger.base, ledger.leg, lam, max(ordinal, 0), "velocities", count)
        ledger.write({
            "event": "velocities",
            "lambda": ledger._key(lam),
            "ordinal": ordinal,
            "call": count,
            "requested": seed,
        })
        return original_velocities(self, temperature, seed)

    context_class.__init__ = seeded_init
    context_class.setVelocitiesToTemperature = seeded_velocities
    context_class._fep_seed_installed = True


def verify_seed_ledger(path: Path, expected_windows: int) -> dict[str, int]:
    """Refuse a seeded leg whose seeds were not applied and read back.

    Every lambda window must have at least one context whose integrator seed was
    set, read back equal and non-zero, and no context may show a mismatch.
    """
    if not path.is_file():
        raise RuntimeError(f"seeded leg wrote no seed ledger at {path}")
    contexts = []
    velocity_reseeds = 0
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        if row.get("event") == "context":
            contexts.append(row)
        elif row.get("event") == "velocities":
            velocity_reseeds += 1
    bad = [row for row in contexts if not row.get("match")]
    if bad:
        raise RuntimeError(
            f"{len(bad)} context(s) in {path} read back a seed other than the one set"
        )
    seeded_lambdas = {
        row["lambda"]
        for row in contexts
        if row.get("readback", {}).get("integrator", 0) != 0
    }
    if len(seeded_lambdas) < expected_windows:
        raise RuntimeError(
            f"{path} records a seeded integrator at {len(seeded_lambdas)} lambda "
            f"values; {expected_windows} windows were expected"
        )
    return {
        "contexts": len(contexts),
        "seeded_lambda_values": len(seeded_lambdas),
        "velocity_reseeds": velocity_reseeds,
    }


def activate_from_env() -> bool:
    """Install the SOMMContext seed hook if ``FEP_SEED`` is set in the environment."""
    import importlib.abc
    import importlib.util

    raw_seed = os.environ.get("FEP_SEED")
    if not raw_seed:
        return False
    base = int(raw_seed)
    leg = os.environ.get("FEP_SEED_LEG", "")
    path = os.environ.get("FEP_SEED_LEDGER", "")
    if leg not in LEG_CODES or not path or base < 1:
        raise RuntimeError(
            "FEP_SEED is set but FEP_SEED_LEG or FEP_SEED_LEDGER is missing or "
            "invalid; refusing to run with a seed that would not be applied"
        )
    ledger = Ledger(path, base, leg)

    class _Wrap(importlib.abc.Loader):
        def __init__(self, inner):
            self._inner = inner

        def create_module(self, spec):
            return self._inner.create_module(spec)

        def exec_module(self, module):
            self._inner.exec_module(module)
            install(module.SOMMContext, ledger)
            print(
                f"[fep_seed_shim] SOMMContext seeded from base {base}, leg {leg}, "
                f"ledger {path}",
                file=sys.stderr,
            )

    class _Finder(importlib.abc.MetaPathFinder):
        def find_spec(self, fullname, path=None, target=None):
            if fullname != TARGET_MODULE:
                return None
            sys.meta_path.remove(self)
            try:
                spec = importlib.util.find_spec(fullname)
            finally:
                sys.meta_path.insert(0, self)
            if spec is None or spec.loader is None:
                return None
            spec.loader = _Wrap(spec.loader)
            return spec

    sys.meta_path.insert(0, _Finder())
    return True
