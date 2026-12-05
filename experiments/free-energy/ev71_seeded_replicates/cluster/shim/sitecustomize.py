"""Give every OpenMM context SOMD2 builds a recorded, derived random seed.

## Why this exists

SOMD2 2026.1.0 has no seed option. Its `Config` (somd2/config/_config.py) has
no field named seed, and the only RNG-related flag, `randomise_velocities`,
defaults to False. Sire builds the thermostat at
`sire/legacy/Convert/__init__.py:260`:

    integrator = openmm.LangevinMiddleIntegrator(temperature, friction, timestep)

and the barostat at line 375 (`openmm.MonteCarloBarostat(...)`), and never calls
`setRandomNumberSeed` on either (no occurrence in the Python sources, and none in
`_SireOpenMM.so`). OpenMM reads a seed of 0 as "choose one when the Context is
created", so every leg of the completed campaign drew an unrecorded seed per
context. A seed written into a receipt without this module would be a label,
not the seed that ran.

## What it does

Only when `FEP_SEED` is set (otherwise it returns at once and the stack is
unmodified), it wraps `sire.legacy.Convert._sommcontext.SOMMContext`, the one
class every Sire dynamics context is built through:

* before the OpenMM Context is created, the integrator and every force with a
  `setRandomNumberSeed` method (MonteCarloBarostat and its variants) are given a
  seed derived from (FEP_SEED, leg, lambda, context ordinal, role);
* after creation the seeds are read back with `getRandomNumberSeed()` from the
  integrator the context holds and from the context's own System, and one JSON
  line per context is appended to `FEP_SEED_LEDGER`;
* `setVelocitiesToTemperature` called without a seed (Sire's crash-recovery
  path, `sire/mol/_dynamics.py:1072`) is given a derived seed, and logged.

The context ordinal counts contexts already recorded in the ledger at that
lambda, so a restarted leg continues the sequence instead of replaying it.

## What it does not reach, stated so nobody calls a run reproducible

* OpenMM's CUDA platform does not promise bitwise-identical trajectories from
  identical seeds unless `DeterministicForces` is set, and it is not set here,
  so two runs with one seed may still diverge. The seed fixes the random
  streams; it does not make the trajectory reproducible.
* NumPy's global RNG is used by SOMD2 only for replica exchange
  (`_repex.py:2091`) and the terminal-flip sampler, both off in this protocol.
  It is not seeded here.
* A Context reinitialised from C++ would restart its stream from the same seed.
  No Python call to `reinitialize` exists in sire or somd2; the C++ side was not
  inspected.
"""

from __future__ import annotations

import json
import os
import sys

_SEED = os.environ.get("FEP_SEED")
_TARGET = "sire.legacy.Convert._sommcontext"
_MAX_SEED = 2147483647  # OpenMM seeds are C int; 0 means "pick one", so never 0
_LEG_CODES = {"bound": 1, "free": 2}
_ROLE_CODES = {"integrator": 1, "force": 2, "velocities": 3}


def derive_seed(base: int, leg: str, lambda_value: float, ordinal: int, role: str,
                index: int = 0) -> int:
    """A deterministic seed in [1, 2**31 - 1] from the run's base seed.

    numpy's SeedSequence hashes the tuple, so neighbouring lambdas and ordinals
    do not get neighbouring seeds.
    """
    import numpy as np

    if int(base) < 1:
        raise ValueError("base seed must be a positive integer; 0 means unseeded")
    words = [
        int(base),
        _LEG_CODES[leg],
        int(round(float(lambda_value) * 1_000_000)) + 1_000_000,
        int(ordinal),
        _ROLE_CODES[role],
        int(index),
    ]
    state = np.random.SeedSequence(words).generate_state(1, dtype=np.uint32)[0]
    return int(state) % (_MAX_SEED - 1) + 1


def _lambda_from_map(map_value) -> float:
    """The lambda Sire will set on this context, read the way SOMMContext reads it."""
    try:
        from sire.base import create_map

        m = create_map(map_value)
        for key in ("lambda", "lambda_value"):
            if m.specified(key):
                return float(m[key].value().as_double())
    except Exception:  # noqa: BLE001 - a missing lambda is recorded, not fatal
        return -1.0
    return 0.0


class Ledger:
    """Append-only JSON-lines record of every seed set and read back."""

    def __init__(self, path: str, base: int, leg: str):
        self.path = path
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

    def write(self, row: dict) -> None:
        row = {"base_seed": self.base, "leg": self.leg, "pid": os.getpid(), **row}
        with open(self.path, "a") as handle:
            handle.write(json.dumps(row, sort_keys=True) + "\n")
            handle.flush()


def install(context_class, ledger: Ledger, lambda_reader=_lambda_from_map) -> None:
    """Wrap `context_class.__init__` and `setVelocitiesToTemperature` in place."""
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
        requested = {}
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
        readback = {}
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
            "match": requested == readback and all(v != 0 for v in readback.values()),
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


def _activate() -> None:
    import importlib.abc
    import importlib.util

    base = int(_SEED)
    leg = os.environ.get("FEP_SEED_LEG", "")
    path = os.environ.get("FEP_SEED_LEDGER", "")
    if leg not in _LEG_CODES or not path or base < 1:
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
            print(f"[fep_seed_shim] SOMMContext seeded from base {base}, leg {leg}, "
                  f"ledger {path}", file=sys.stderr)

    class _Finder(importlib.abc.MetaPathFinder):
        def find_spec(self, fullname, path=None, target=None):
            if fullname != _TARGET:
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


if _SEED:
    _activate()
