"""Deterministic RNG seed derivation and OpenMM/Loch seed ledger helpers.

OpenFE/OpenMMTools construct ``openmm.Context`` instances via ``ContextCache``
with default seed 0 on integrators and stochastic forces (choosing an OS RNG
seed at Context creation). This module provides:

* ``derive_seed``: deterministic 31-bit positive integer seeds from
  ``(base_seed, leg, lambda_value, ordinal, role, index)`` via
  ``numpy.random.SeedSequence``.
* ``derive_loch_seed``: deterministic 31-bit positive integer seeds for Loch
  GCMC equilibration and production stages across replicates.
* ``Ledger``, ``install``, and ``install_openmm``: wrap
  ``openmm.openmm.Context`` (and optionally
  ``sire.legacy.Convert._sommcontext.SOMMContext``) before Context construction
  so every stochastic integrator, stochastic force, and velocity assignment
  receives a derived seed and records read-back values into
  ``seed_ledger.jsonl``.
* ``verify_seed_ledger``: validate that every recorded context matches its
  requested seeds and (for multiplexed OpenFE ``ContextCache`` runs) that
  stochastic integrator and host RNG seeds were applied and read back.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import random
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
OPENMM_TARGET_MODULE = "openmm.openmm"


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


def _lambda_from_openmm_system(system: Any) -> float:
    """Extract the initial alchemical lambda global parameter on an OpenMM System."""
    try:
        for index in range(system.getNumForces()):
            force = system.getForce(index)
            if not hasattr(force, "getNumGlobalParameters"):
                continue
            for p_idx in range(force.getNumGlobalParameters()):
                if force.getGlobalParameterName(p_idx) in (
                    "lambda_sterics_core",
                    "lambda_electrostatics_core",
                ):
                    return float(force.getGlobalParameterDefaultValue(p_idx))
    except Exception:  # noqa: BLE001 - non-alchemical system defaults to 0.0
        return 0.0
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


def _seed_context_components(
    ledger: Ledger,
    system: Any,
    integrator: Any,
    lam: float,
) -> tuple[int, dict[str, int]]:
    """Apply one deterministic context seed across stochastic integrator and forces.

    OpenMM CUDA/OpenCL Platforms share a single ``IntegrationUtilities`` RNG
    across the integrator and stochastic forces (``AndersenThermostat``,
    ``MonteCarloBarostat``) inside one ``Context`` and fail if their seeds differ.
    """
    ordinal = ledger.next_ordinal(lam)
    seed = derive_seed(ledger.base, ledger.leg, lam, ordinal, "integrator")
    requested: dict[str, int] = {}
    if hasattr(integrator, "setRandomNumberSeed") and hasattr(integrator, "getRandomNumberSeed"):
        integrator.setRandomNumberSeed(seed)
        requested["integrator"] = seed
    for index in range(system.getNumForces()):
        force = system.getForce(index)
        if hasattr(force, "setRandomNumberSeed") and hasattr(force, "getRandomNumberSeed"):
            force.setRandomNumberSeed(seed)
            requested[f"force{index}:{type(force).__name__}"] = seed
    return ordinal, requested


def _record_context_readback(
    ctx_obj: Any,
    ledger: Ledger,
    lam: float,
    ordinal: int,
    integrator: Any,
    requested: dict[str, int],
) -> None:
    """Read back integrator and force seeds after Context creation and log to ledger."""
    readback: dict[str, int] = {}
    held = ctx_obj.getIntegrator()
    if hasattr(held, "getRandomNumberSeed"):
        readback["integrator"] = int(held.getRandomNumberSeed())
    held_system = ctx_obj.getSystem()
    for index in range(held_system.getNumForces()):
        force = held_system.getForce(index)
        if hasattr(force, "getRandomNumberSeed"):
            readback[f"force{index}:{type(force).__name__}"] = int(
                force.getRandomNumberSeed()
            )
    ctx_obj._fep_seed_lambda = lam
    ctx_obj._fep_seed_ordinal = ordinal
    stochastic = bool(requested)
    if stochastic:
        match = requested == readback and all(value != 0 for value in readback.values())
    else:
        match = readback == {}
    ledger.write({
        "event": "context",
        "lambda": ledger._key(lam),
        "ordinal": ordinal,
        "integrator_type": type(integrator).__name__,
        "stochastic": stochastic,
        "requested": requested,
        "readback": readback,
        "match": match,
    })


def _wrap_velocities(original_velocities: Any, ledger: Ledger) -> Any:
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

    return seeded_velocities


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
        ordinal, requested = _seed_context_components(ledger, system, integrator, lam)
        original_init(self, system, integrator, platform, metadata, map)
        _record_context_readback(self, ledger, lam, ordinal, integrator, requested)

    context_class.__init__ = seeded_init
    context_class.setVelocitiesToTemperature = _wrap_velocities(original_velocities, ledger)
    context_class._fep_seed_installed = True


def install_openmm(ledger: Ledger, context_class: Any | None = None) -> None:
    """Wrap ``openmm.openmm.Context.__init__`` and ``setVelocitiesToTemperature``."""
    import openmm.openmm as omm_mod

    target_cls = omm_mod.Context if context_class is None else context_class
    if getattr(target_cls, "_fep_openmm_seed_installed", False):
        return
    original_init = target_cls.__init__
    original_velocities = target_cls.setVelocitiesToTemperature
    system_type = omm_mod.System
    integrator_type = omm_mod.Integrator

    def seeded_openmm_init(self, *args, **kwargs):
        system = kwargs["system"] if "system" in kwargs else (args[0] if len(args) >= 1 else None)
        integrator = (
            kwargs["integrator"] if "integrator" in kwargs else (args[1] if len(args) >= 2 else None)
        )
        if not (isinstance(system, system_type) and isinstance(integrator, integrator_type)):
            return original_init(self, *args, **kwargs)
        lam = _lambda_from_openmm_system(system)
        ordinal, requested = _seed_context_components(ledger, system, integrator, lam)
        original_init(self, *args, **kwargs)
        _record_context_readback(self, ledger, lam, ordinal, integrator, requested)

    target_cls.__init__ = seeded_openmm_init
    target_cls.setVelocitiesToTemperature = _wrap_velocities(original_velocities, ledger)
    target_cls._fep_openmm_seed_installed = True


def verify_seed_ledger(
    path: Path,
    expected_windows: int = 1,
    *,
    multiplexed_contexts: bool = True,
) -> dict[str, int]:
    """Refuse a seeded leg whose seeds were not applied and read back.

    For ``multiplexed_contexts=True`` (OpenFE ``HybridRepexSampler`` via
    ``openmmtools.cache.ContextCache``), requires zero mismatched context rows,
    at least one context row with ``readback["integrator"] > 0``, and at least
    one positive ``host_rng`` row. For ``multiplexed_contexts=False``, requires
    at least ``expected_windows`` distinct seeded lambda values.
    """
    if not path.is_file():
        raise RuntimeError(f"seeded leg wrote no seed ledger at {path}")
    contexts = []
    velocity_reseeds = 0
    host_rng_seeds: list[int] = []
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        event = row.get("event")
        if event == "context":
            contexts.append(row)
        elif event == "velocities":
            velocity_reseeds += 1
        elif event == "host_rng":
            req = row.get("requested", 0)
            if isinstance(req, int) and not isinstance(req, bool):
                host_rng_seeds.append(req)
    bad = [row for row in contexts if not row.get("match")]
    if bad:
        raise RuntimeError(
            f"{len(bad)} context(s) in {path} read back a seed other than the one set"
        )
    seeded_lambdas = {
        row["lambda"]
        for row in contexts
        if row.get("readback", {}).get("integrator", 0) > 0
    }
    has_stochastic_integrator = any(
        int(row.get("readback", {}).get("integrator", 0)) > 0
        for row in contexts
    )
    if multiplexed_contexts:
        if not contexts:
            raise RuntimeError(f"{path} records zero OpenMM Context initializations")
        if not has_stochastic_integrator:
            raise RuntimeError(
                f"{path} records no Context row with readback integrator seed > 0"
            )
        if not any(seed > 0 for seed in host_rng_seeds):
            raise RuntimeError(
                f"{path} records no host_rng row with positive requested seed"
            )
    elif len(seeded_lambdas) < expected_windows:
        raise RuntimeError(
            f"{path} records a seeded integrator at {len(seeded_lambdas)} lambda "
            f"values; {expected_windows} windows were expected"
        )
    return {
        "contexts": len(contexts),
        "seeded_lambda_values": len(seeded_lambdas),
        "velocity_reseeds": velocity_reseeds,
        "host_rng_seeded": int(any(seed > 0 for seed in host_rng_seeds)),
    }


def activate_from_env() -> bool:
    """Install OpenMM/host/optional SOMMContext seed hooks when ``FEP_SEED`` is set."""
    import importlib.abc
    import importlib.util
    import numpy as np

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
    host_seed = derive_seed(base, leg, 0.0, 0, "velocities", 999)
    random.seed(host_seed)
    np.random.seed(host_seed)
    ledger.write({"event": "host_rng", "requested": host_seed})

    # Hook already-imported OpenMM/SOMMContext modules if activate_from_env runs late.
    if OPENMM_TARGET_MODULE in sys.modules:
        mod = sys.modules[OPENMM_TARGET_MODULE]
        if hasattr(mod, "Context"):
            install_openmm(ledger, mod.Context)
    elif "openmm" in sys.modules:
        mod = sys.modules["openmm"]
        if hasattr(mod, "Context"):
            install_openmm(ledger, mod.Context)
    if TARGET_MODULE in sys.modules:
        mod = sys.modules[TARGET_MODULE]
        if hasattr(mod, "SOMMContext"):
            install(mod.SOMMContext, ledger)

    class _Wrap(importlib.abc.Loader):
        def __init__(self, inner, fullname: str):
            self._inner = inner
            self._fullname = fullname

        def create_module(self, spec):
            return self._inner.create_module(spec)

        def exec_module(self, module):
            self._inner.exec_module(module)
            if self._fullname == OPENMM_TARGET_MODULE and hasattr(module, "Context"):
                install_openmm(ledger, module.Context)
                print(
                    f"[fep_seed_shim] openmm.Context seeded from base {base}, leg {leg}, "
                    f"ledger {path}",
                    file=sys.stderr,
                )
            elif self._fullname == TARGET_MODULE and hasattr(module, "SOMMContext"):
                install(module.SOMMContext, ledger)
                print(
                    f"[fep_seed_shim] SOMMContext seeded from base {base}, leg {leg}, "
                    f"ledger {path}",
                    file=sys.stderr,
                )

    class _Finder(importlib.abc.MetaPathFinder):
        def find_spec(self, fullname, path=None, target=None):
            if fullname not in (OPENMM_TARGET_MODULE, TARGET_MODULE):
                return None
            sys.meta_path.remove(self)
            try:
                spec = importlib.util.find_spec(fullname)
            finally:
                sys.meta_path.insert(0, self)
            if spec is None or spec.loader is None:
                return None
            spec.loader = _Wrap(spec.loader, fullname)
            return spec

    sys.meta_path.insert(0, _Finder())
    return True
