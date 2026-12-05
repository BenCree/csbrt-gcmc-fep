"""Two-sided unit tests for adjacent-B Hamiltonian/Metropolis GCI replica exchange."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import sys
from types import SimpleNamespace
from typing import Sequence

import numpy as np

try:
    import pytest  # type: ignore[import-not-found]
except ModuleNotFoundError:  # pragma: no cover - fallback when pytest is absent in loch-gcmc
    class _SkipTest(Exception):
        pass

    class _RaisesCtx:
        def __init__(self, exc_type: type[BaseException], match: str | None = None) -> None:
            self.exc_type = exc_type
            self.match = match

        def __enter__(self) -> "_RaisesCtx":
            return self

        def __exit__(self, exc_type, exc_val, _tb) -> bool:
            import re

            if exc_type is None:
                raise AssertionError(f"Expected {self.exc_type.__name__}, nothing raised")
            if not issubclass(exc_type, self.exc_type):
                return False
            if self.match and not re.search(self.match, str(exc_val)):
                raise AssertionError(f"Pattern {self.match!r} did not match {str(exc_val)!r}")
            return True

    class _ApproxValue:
        def __init__(self, expected: float, rel: float = 1e-6, abs: float = 1e-12) -> None:
            self.expected = float(expected)
            self.rel = rel
            self.abs = abs

        def __eq__(self, other: object) -> bool:
            actual = float(other)  # type: ignore[arg-type]
            tol = max(self.abs, self.rel * abs(self.expected))
            return math.isclose(actual, self.expected, rel_tol=0.0, abs_tol=tol)

    class _PytestFallback:
        @staticmethod
        def raises(exc_type: type[BaseException], match: str | None = None) -> _RaisesCtx:
            return _RaisesCtx(exc_type, match=match)

        @staticmethod
        def approx(expected: float, rel: float = 1e-6, abs: float = 1e-12) -> _ApproxValue:
            return _ApproxValue(expected, rel=rel, abs=abs)

        @staticmethod
        def importorskip(name: str):
            import importlib

            try:
                return importlib.import_module(name)
            except ImportError as err:
                raise _SkipTest(f"missing optional dependency {name}") from err

    pytest = _PytestFallback()  # type: ignore[assignment]

SRC_DIR = Path(__file__).resolve().parents[1] / "src" / "csbrt"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import gci_analyse as GA  # noqa: E402
import gci_rex as GR  # noqa: E402
from pipeline_utils import query_num_waters, validate_recorded_outputs  # noqa: E402


# Two-conformation binding site energies E(s, N) in kT units (s in {0, 1}, N = 0..4).
# Conformation s=0 binds 1 water strongly (B~-5.5), while s=1 binds 2 waters
# cooperatively (midpoint B*=-1.0 between (0, 1) and (1, 2)) plus a 3rd water at B=+0.5.
# Steric clash prevents s=0 <-> s=1 isomerization when N >= 1, so walkers at B >= -2.5
# cannot relax conformation independently; REX swaps walkers down to B=-7.0 where N=0
# unlocks s=0 <-> s=1 and returns equilibrated conformations across the schedule.
_COUPLED_ENERGY_KT = {
    0: {0: 0.0, 1: -5.5, 2: 2.0, 3: 50.0, 4: 100.0},
    1: {0: 1.5, 1: -3.0, 2: -6.5, 3: -6.0, 4: 50.0},
}


def _exact_occupancy(b_val: float) -> float:
    log_terms: list[tuple[int, float]] = []
    for s_energies in _COUPLED_ENERGY_KT.values():
        for n, e in s_energies.items():
            log_terms.append((n, -e + n * float(b_val)))
    m = max(lw for _, lw in log_terms)
    weights = [(n, math.exp(lw - m)) for n, lw in log_terms]
    total = sum(w for _, w in weights)
    return sum(n * w for n, w in weights) / total


class _CooperativeBarrierSimulator:
    """Fast pure-Python grand-canonical simulator with sterically coupled trapping."""

    def __init__(
        self,
        n_walkers: int,
        seed: int,
        *,
        initial_n: Sequence[int],
        initial_s: Sequence[int],
        moves_per_cycle: int = 20,
        ghost_capacity: int = 20,
        conf_flip_prob: float = 0.25,
    ) -> None:
        self.waters = [int(v) for v in initial_n]
        self.confs = [int(v) for v in initial_s]
        if len(self.waters) != n_walkers or len(self.confs) != n_walkers:
            raise ValueError("initial_n and initial_s lengths must match n_walkers")
        self.rng = np.random.default_rng(int(seed))
        self.moves_per_cycle = int(moves_per_cycle)
        self.ghost_capacity = int(ghost_capacity)
        self.conf_flip_prob = float(conf_flip_prob)
        self.max_n = 4

    def step(self, assignments: dict[int, float]) -> dict[int, GR.StepObservation]:
        obs: dict[int, GR.StepObservation] = {}
        for wid, target_b in sorted(assignments.items()):
            n = self.waters[wid]
            s = self.confs[wid]
            if n == 0 and float(self.rng.random()) < self.conf_flip_prob:
                s_new = 1 - s
                dlog_s = -(_COUPLED_ENERGY_KT[s_new][0] - _COUPLED_ENERGY_KT[s][0])
                if dlog_s >= 0.0 or float(self.rng.random()) < math.exp(dlog_s):
                    s = s_new
            ins = 0
            dels = 0
            energies = _COUPLED_ENERGY_KT[s]
            for _ in range(self.moves_per_cycle):
                if float(self.rng.random()) < 0.5:
                    if n < self.max_n:
                        dlog = -(energies[n + 1] - energies[n]) + float(target_b)
                        if dlog >= 0.0 or float(self.rng.random()) < math.exp(dlog):
                            n += 1
                            ins += 1
                else:
                    if n > 0:
                        dlog = -(energies[n - 1] - energies[n]) - float(target_b)
                        if dlog >= 0.0 or float(self.rng.random()) < math.exp(dlog):
                            n -= 1
                            dels += 1
            self.waters[wid] = n
            self.confs[wid] = s
            obs[wid] = GR.StepObservation(
                walker_id=wid,
                sphere_waters=n,
                ghost_pool=self.ghost_capacity - n,
                delta_accepted_moves=ins + dels,
                delta_accepted_attempts=ins + dels,
                delta_insertions=ins,
                delta_deletions=dels,
            )
        return obs


def test_bistable_kinetic_trap_rescue_and_gci_analyse_integration(tmp_path: Path) -> None:
    """Verify gci_rex rescues sterically coupled kinetic traps and plugs into gci_analyse."""
    b_values = list(np.linspace(-7.0, 2.0, 19))
    n_states = len(b_values)
    cycles = 8000
    attempts = 20
    md_steps = 100
    radius = 6.0
    std_vol = GR.GCI_STANDARD_VOLUME_ANGSTROM3
    kt = 0.59248475
    mu_hyd = -6.09
    # Alternating conformations s=0 (N=1) and s=1 (N=2) lock walkers near B*=-1.0 without REX.
    init_s = [1 if (idx % 2 == 1) else 0 for idx in range(n_states)]
    init_n = [2 if s == 1 else 1 for s in init_s]

    # Control: independent (uncoupled) walkers stay kinetically trapped in their
    # initial conformations, producing monotonicity inversions and large bias.
    indep_sim = _CooperativeBarrierSimulator(
        n_states,
        seed=202601,
        initial_n=init_n,
        initial_s=init_s,
        moves_per_cycle=attempts,
        conf_flip_prob=0.12,
    )
    indep_history = [[] for _ in range(n_states)]
    for _ in range(cycles):
        obs = indep_sim.step({k: b_values[k] for k in range(n_states)})
        for k in range(n_states):
            indep_history[k].append(obs[k].sphere_waters)
    indep_means = np.array([np.mean(h[cycles // 2 :]) for h in indep_history], dtype=float)
    exact_means = np.array([_exact_occupancy(b) for b in b_values], dtype=float)
    indep_max_err = float(np.max(np.abs(indep_means - exact_means)))
    indep_violations = GA.monotonicity_violations(np.array(b_values), indep_means)
    assert indep_max_err > 0.4 and len(indep_violations) > 0

    # Active: gci_rex runs the exact same simulator with adjacent-B Metropolis swaps.
    rex_dir = tmp_path / "rex_run"
    rex_sim = _CooperativeBarrierSimulator(
        n_states,
        seed=202601,
        initial_n=init_n,
        initial_s=init_s,
        moves_per_cycle=attempts,
        conf_flip_prob=0.12,
    )
    shared_meta = {
        "input_prmtop_sha256": "a" * 64,
        "input_rst7_sha256": "b" * 64,
        "radius_angstrom": radius,
        "standard_volume_angstrom3": std_vol,
        "adams_shift": 0.0,
        "bulk_sampling_probability": 0.0,
        "temperature_K": 298.15,
        "sphere_centre_angstrom": [0.0, 0.0, 0.0],
        "reference": "resname DUM and atomname SPH",
        "num_ghost_waters": 20,
    }
    summary = GR.run_rex_protocol(
        output_dir=rex_dir,
        prefix="bistable",
        b_values=b_values,
        step_fn=rex_sim.step,
        cycles=cycles,
        attempts=attempts,
        md_steps=md_steps,
        rex_seed=99001,
        walker_seeds=[100 + k for k in range(n_states)],
        shared_metadata=shared_meta,
        swap_interval=1,
        kt_kcal_per_mol_val=kt,
        mu_hydration=mu_hyd,
    )

    assert (rex_dir / "gci_rex_summary.json").is_file()
    assert summary["overall_swap_acceptance_rate"] > 0.1
    assert sum(summary["walker_round_trips"]) > 0

    # Verify gci_window.complete.json markers validate and gci_analyse consumes them directly.
    for k in range(n_states):
        validate_recorded_outputs(rex_dir / f"window_{k:02d}" / "gci_window.complete.json")

    windows = GA.read_windows(rex_dir, "bistable")
    GA.require_consistent_windows(windows)
    n_tail = cycles // 2
    rex_means = np.array([GA.tail_statistics(w, n_tail=n_tail)["mean_N"] for w in windows], dtype=float)
    rex_violations = GA.monotonicity_violations(np.array(b_values), rex_means)
    assert len(rex_violations) == 0

    max_err = float(np.max(np.abs(rex_means - exact_means)))
    assert max_err < 0.05, f"REX occupancy error {max_err:.4f} exceeded 0.05 waters"

    df_rex, ext_rex = GA.compute_df_bind(2, np.array(b_values), rex_means, kt, mu_hyd)
    df_exact, ext_exact = GA.compute_df_bind(2, np.array(b_values), exact_means, kt, mu_hyd)
    assert not ext_rex and not ext_exact
    assert abs(df_rex - df_exact) < 0.05, (
        f"dF_bind(2) mismatch: df_rex={df_rex:.4f}, df_exact={df_exact:.4f}"
    )


def test_metropolis_swap_acceptance_probability_conservation_and_reproducibility() -> None:
    """Verify exact Metropolis ratio, bijection conservation, and RNG determinism."""
    # Exact acceptance probabilities
    assert GR.metropolis_swap_acceptance(3, 1, -10.0, -8.0) == pytest.approx(1.0)
    assert GR.metropolis_swap_acceptance(2, 2, -10.0, -8.0) == pytest.approx(1.0)
    expected_down = math.exp((1 - 3) * (-8.0 - (-10.0)))  # exp(-4)
    assert GR.metropolis_swap_acceptance(1, 3, -10.0, -8.0) == pytest.approx(expected_down)

    # Empirical Bernoulli check against exp(-1.5) over 20,000 draws
    b_pair = [-9.0, -7.5]
    waters_pair = [0, 1]  # delta = (0 - 1)*1.5 = -1.5 -> p = exp(-1.5)
    rng = np.random.default_rng(12345)
    accepts = 0
    trials = 20000
    for _ in range(trials):
        _, acc = GR.metropolis_swap_sweep(b_pair, [0, 1], waters_pair, rng, parity=0)
        accepts += acc
    p_expected = math.exp(-1.5)
    p_empirical = accepts / trials
    se = math.sqrt(p_expected * (1.0 - p_expected) / trials)
    assert abs(p_empirical - p_expected) < 4.0 * se

    # Conservation of bijection & deterministic reproducibility across 50 sweeps
    b_sched = [-12.0, -10.0, -8.0, -6.0, -4.0]
    w_waters = [0, 2, 1, 3, 2]
    total_w = sum(w_waters)
    runs = []
    for seed in (777, 777, 888):
        r = np.random.default_rng(seed)
        mapping = [0, 1, 2, 3, 4]
        pa = [0] * 4
        pc = [0] * 4
        for step_idx in range(50):
            mapping, _ = GR.metropolis_swap_sweep(
                b_sched, mapping, w_waters, r, parity=step_idx % 2, pair_attempts=pa, pair_accepts=pc
            )
            assert set(mapping) == {0, 1, 2, 3, 4}
            assert sum(w_waters[w] for w in mapping) == total_w
        runs.append((mapping, pa, pc))
    assert runs[0] == runs[1]
    assert runs[0] != runs[2]


class _ScalarHolder:
    def __init__(self, val: float) -> None:
        self._val = float(val)

    def value(self) -> float:
        return self._val


class _SpaceHolder:
    def __init__(self, vol: float) -> None:
        self._vol = float(vol)

    def volume(self) -> _ScalarHolder:
        return _ScalarHolder(self._vol)


def test_set_sampler_target_b_and_corrupt_adams_detection() -> None:
    """Verify in-place Adams/mu update across 36 B values and fail-closed corruption checks."""
    radius = 6.0
    std_vol = GR.GCI_STANDARD_VOLUME_ANGSTROM3
    beta = 1.0 / (0.0019872041 * 298.15)
    box_vol = 200000.0
    gcmc_vol = (4.0 * math.pi * radius**3) / 3.0

    mock_sampler = SimpleNamespace(
        _beta=beta,
        _adams_shift=0.0,
        _standard_volume=_ScalarHolder(std_vol),
        _radius=_ScalarHolder(radius),
        _space=_SpaceHolder(box_vol),
        _excess_chemical_potential=_ScalarHolder(-6.09),
        _exp_B=1.0,
        _exp_minus_B=1.0,
        _exp_B_bulk=1.0,
        _exp_minus_B_bulk=1.0,
    )

    b_grid = np.linspace(-30.0, -4.0, 36)
    for b_val in b_grid:
        actual = GR.set_sampler_target_b(mock_sampler, float(b_val))
        assert actual == pytest.approx(float(b_val), abs=1.0e-9)
        expected_mu = (float(b_val) - math.log(gcmc_vol / std_vol)) / beta
        assert GR._read_scalar_value(mock_sampler._excess_chemical_potential) == pytest.approx(
            expected_mu, abs=1.0e-9
        )

    # Two-sided negative checks: any corrupted exponential fails assert_loch_adams_matches
    GR.set_sampler_target_b(mock_sampler, -8.5)
    mock_sampler._exp_B *= 1.05
    with pytest.raises(RuntimeError, match="Adams mismatch"):
        GR.assert_loch_adams_matches(mock_sampler, -8.5)

    GR.set_sampler_target_b(mock_sampler, -8.5)
    mock_sampler._exp_minus_B *= 0.95
    with pytest.raises(RuntimeError, match="Adams mismatch"):
        GR.assert_loch_adams_matches(mock_sampler, -8.5)

    GR.set_sampler_target_b(mock_sampler, -8.5)
    mock_sampler._exp_B_bulk *= 1.1
    with pytest.raises(RuntimeError, match="bulk Adams mismatch"):
        GR.assert_loch_adams_matches(mock_sampler, -8.5)


def test_cli_gci_rex_dry_run_and_schedule_validation(tmp_path: Path) -> None:
    """Verify cli gci-rex --dry-run and invalid schedule rejection."""
    import cli as csbrt_cli  # noqa: PLC0415

    with pytest.raises(ValueError, match="strictly increasing"):
        GR.validate_b_schedule([-10.0, -10.0, -8.0])
    with pytest.raises(ValueError, match="exceeds"):
        GR.validate_b_schedule([-90.0, -8.0])

    cfg_path = tmp_path / "run.json"
    cfg_path.write_text(
        json.dumps({
            "output_dir": str(tmp_path / "out"),
            "ligand_name": "cmpd_9",
            "gci_rex": {
                "prmtop": str(tmp_path / "sys.prmtop"),
                "rst7": str(tmp_path / "sys.rst7"),
                "sphere_centre": [16.1, 2.6, 48.9],
                "sphere_radius": 6.0,
                "b_min": -30.0,
                "b_max": -4.0,
                "num_windows": 36,
                "num_workers": 4,
                "devices": "0",
            },
        }),
        encoding="utf-8",
    )
    csbrt_cli.main(["--config", str(cfg_path), "gci-rex", "--dry-run"])


def test_query_num_waters_zero_and_one_arg_samplers() -> None:
    """Verify query_num_waters handles 0-arg (loch 2025.2) and 1-arg (context) APIs."""

    class _ZeroArgSampler:
        def num_waters(self) -> int:
            return 4

    class _OneArgSampler:
        def __init__(self) -> None:
            self.seen_contexts: list[object] = []

        def num_waters(self, context: object = None) -> int:
            self.seen_contexts.append(context)
            return 99 if context is None else 7

    class _UninspectableFallbackCallable:
        __signature__ = "not_inspectable"

        def __call__(self, *args: object) -> int:
            if args:
                raise TypeError("num_waters() takes 1 positional argument but 2 were given")
            return 5

    class _FailingZeroArgSampler:
        def num_waters(self) -> int:
            raise RuntimeError("OpenMM context is not set!")

    sentinel = object()
    assert GR._query_num_waters(_ZeroArgSampler(), sentinel) == 4
    assert query_num_waters(_ZeroArgSampler(), sentinel) == 4
    assert query_num_waters(_ZeroArgSampler(), None) == 4

    one_arg = _OneArgSampler()
    assert GR._query_num_waters(one_arg, sentinel) == 7
    assert one_arg.seen_contexts == [sentinel]
    assert GR._query_num_waters(one_arg, None) == 99

    fallback_sampler = SimpleNamespace(num_waters=_UninspectableFallbackCallable())
    assert GR._query_num_waters(fallback_sampler, sentinel) == 5

    with pytest.raises(RuntimeError, match="OpenMM context is not set"):
        GR._query_num_waters(_FailingZeroArgSampler(), sentinel)


def test_gci_rex_temperature_matches_300k_standard() -> None:
    """Verify gci_rex uses 300.0 K so mu-to-B matches ev71_loch_common.TEMPERATURE."""
    assert GR.TEMPERATURE_K == pytest.approx(300.0, abs=1.0e-12)
    radius = 6.0
    std_vol = GR.GCI_STANDARD_VOLUME_ANGSTROM3
    k_b = 0.0019872042586408316
    beta_300 = 1.0 / (k_b * 300.0)
    gcmc_vol = (4.0 * math.pi * radius**3) / 3.0
    box_vol = 200000.0
    target_b = -30.0

    # Derive mu at 300.0 K vs mismatched 298.15 K while sampler beta runs at 300.0 K.
    mu_300 = (target_b - math.log(gcmc_vol / std_vol)) / beta_300
    b_from_300 = beta_300 * mu_300 + math.log(gcmc_vol / std_vol)
    assert b_from_300 == pytest.approx(target_b, abs=1.0e-9)

    mu_298 = (target_b - math.log(gcmc_vol / std_vol)) * (k_b * 298.15)
    b_mismatched = beta_300 * mu_298 + math.log(gcmc_vol / std_vol)
    mismatched_sampler = SimpleNamespace(
        _beta=beta_300,
        _adams_shift=0.0,
        _standard_volume=_ScalarHolder(std_vol),
        _radius=_ScalarHolder(radius),
        _space=_SpaceHolder(box_vol),
        _excess_chemical_potential=_ScalarHolder(mu_298),
        _exp_B=math.exp(b_mismatched),
        _exp_minus_B=math.exp(-b_mismatched),
        _exp_B_bulk=math.exp(b_mismatched + math.log(box_vol / gcmc_vol)),
        _exp_minus_B_bulk=math.exp(-(b_mismatched + math.log(box_vol / gcmc_vol))),
    )
    with pytest.raises(RuntimeError, match="Loch Adams mismatch"):
        GR.assert_loch_adams_matches(mismatched_sampler, target_b)


def test_set_sampler_target_b_with_real_sire_units_when_available() -> None:
    """Exercise Sire units, 300 K b_to_mu consistency, and loch GCMCSampler inside loch-gcmc."""
    loch = pytest.importorskip("loch")
    sr = pytest.importorskip("sire")
    import ev71_loch_common as ELC
    import gci_common as GC

    assert GR.TEMPERATURE_K == pytest.approx(ELC.TEMPERATURE_K, abs=1.0e-12)
    assert ELC.TEMPERATURE == "300 K"

    radius = 6.0
    std_vol = GC.GCI_STANDARD_VOLUME_ANGSTROM3
    box_vol = 250000.0
    gcmc_vol = GC.sphere_volume_angstrom3(radius)
    beta_loch = 1.0 / float(sr.units.k_boltz.to("kcal/(mol*kelvin)") * ELC.TEMPERATURE_K)

    # Exact 300 K mu_from_target_b at B=-30.0 satisfies assert_loch_adams_matches.
    target_b = -30.0
    mu_300 = GC.mu_from_target_b(
        target_b,
        radius_angstrom=radius,
        standard_volume_angstrom3=std_vol,
        temperature_K=GR.TEMPERATURE_K,
    )
    b_from_loch = beta_loch * mu_300 + math.log(gcmc_vol / std_vol)
    b_bulk = b_from_loch + math.log(box_vol / gcmc_vol)
    assert b_from_loch == pytest.approx(target_b, abs=1.0e-9)

    mock_sire_sampler = SimpleNamespace(
        _beta=beta_loch,
        _adams_shift=0.0,
        _standard_volume=sr.u(f"{std_vol} A^3"),
        _radius=sr.u(f"{radius} A"),
        _space=_SpaceHolder(box_vol),
        _excess_chemical_potential=sr.u(f"{mu_300} kcal/mol"),
        _exp_B=math.exp(b_from_loch),
        _exp_minus_B=math.exp(-b_from_loch),
        _exp_B_bulk=math.exp(b_bulk),
        _exp_minus_B_bulk=math.exp(-b_bulk),
    )
    assert GR.assert_loch_adams_matches(mock_sire_sampler, target_b) == pytest.approx(
        target_b, abs=1.0e-9
    )

    actual = GR.set_sampler_target_b(mock_sire_sampler, -11.25)
    assert actual == pytest.approx(-11.25, abs=1.0e-9)
    assert abs(float(mock_sire_sampler._excess_chemical_potential.value())) > 0.0

    # Verify real loch.GCMCSampler.num_waters works through _query_num_waters without TypeError.
    uninit_sampler = loch.GCMCSampler.__new__(loch.GCMCSampler)
    uninit_sampler._reference = None
    uninit_sampler._is_bulk = False
    uninit_sampler._N = 6
    assert GR._query_num_waters(uninit_sampler, object()) == 6
    assert query_num_waters(uninit_sampler, object()) == 6


if __name__ == "__main__":
    import tempfile

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        (tmp / "t1").mkdir()
        test_bistable_kinetic_trap_rescue_and_gci_analyse_integration(tmp / "t1")
        test_metropolis_swap_acceptance_probability_conservation_and_reproducibility()
        test_set_sampler_target_b_and_corrupt_adams_detection()
        (tmp / "t4").mkdir()
        test_cli_gci_rex_dry_run_and_schedule_validation(tmp / "t4")
        test_query_num_waters_zero_and_one_arg_samplers()
        test_gci_rex_temperature_matches_300k_standard()
        test_set_sampler_target_b_with_real_sire_units_when_available()
        print("ALL_7_GCI_REX_TESTS_PASSED")
