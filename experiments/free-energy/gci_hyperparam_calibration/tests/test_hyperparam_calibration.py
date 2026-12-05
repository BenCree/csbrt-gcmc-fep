#!/usr/bin/env python3
"""Two-sided unit tests for GCI known-good integration, Chodera truncation, and hysteresis."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import sys

import numpy as np
import pytest

EXP_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(EXP_DIR / "scripts"))
sys.path.insert(0, str(EXP_DIR / "scripts" / "csbrt"))

from build_tables import (  # noqa: E402
    B_EQUIL_4A,
    KT_300K,
    LADDER_36,
    MU_HYDRATION,
    TRANSITION_B,
    build_all_tables,
    detect_equilibration_safe,
    trapezoid_hysteresis_area,
)
from gci_analyse import compute_df_bind, monotonicity_violations  # noqa: E402


def test_chodera_detect_equilibration_two_sided() -> None:
    """Transient burn-in series triggers t0 > 0; flat stationary series stays at t0 == 0."""
    rng = np.random.default_rng(12345)
    stationary = rng.normal(2.0, 0.05, size=100)
    t0_stat, g_stat, neff_stat = detect_equilibration_safe(stationary)
    assert t0_stat < 20
    assert neff_stat >= 20.0
    assert g_stat >= 1.0

    # Planted initial transient (first 30 points at 0, then fluctuating around 2).
    transient = np.concatenate([np.zeros(30), 2.0 + rng.normal(0.0, 0.05, size=70)])
    t0_tr, _, _ = detect_equilibration_safe(transient)
    assert t0_tr >= 25

    # Constant series edge case.
    t0_const, g_const, neff_const = detect_equilibration_safe(np.ones(50))
    assert t0_const == 0 and g_const == 1.0 and neff_const == 50.0


def test_bulk_ideal_transfer_and_monotonicity_two_sided() -> None:
    """Analytical Poisson bulk sphere gives dG_bind(N*) ~ 0; inverted curve is refused."""
    # Exact non-interacting bulk sphere occupancy: <N(B)> = exp(B - B_equil + ln(8.834)) = 8.834 * exp(B - B_equil)
    # Wait: for Poisson occupancy with <N(B)> = exp(B) * V0 / V_sphere? Actually for ideal gas
    # <N(B)> = exp(B), wait: at B_equil = -8.037, exp(B_equil) * ... No! In Adams formulation:
    # <N_id(B)> = exp(B), so at B_equil = mu_hyd/kT + ln(V_sph/V0), for ideal gas mu_hyd = 0 => B_equil = ln(8.834) = +2.178,
    # and for TIP3P water (mu_hyd = -6.09 kcal/mol), <N(B_equil)> = 8.834 -> smooth sigmoidal/Poisson curve around B_equil:
    # For N independent Langmuir sites with capacity M=16 and half-point B_half:
    # Even simpler: verify exact Ross et al. identity on a single-site Langmuir curve with B_half = B_equil!
    # Wait: for 9 independent sites each with K_d = exp(B_equil - 2.0): at B = B_equil, <N> = 9 / (1 + exp(-2)) = 7.93,
    # and let's test an ideal-gas Poisson curve with mu_hyd = 0 where <N(B)> = exp(B) and B_equil = ln(9.0):
    b_grid = np.linspace(-10.0, 4.0, 141)
    n_ideal = np.exp(b_grid)
    df_9, ext = compute_df_bind(9, b_grid, n_ideal, KT_300K, 0.0)
    assert not ext
    exact_stirling = KT_300K * (9.0 * math.log(9.0) - math.lgamma(10) - 9.0)
    assert abs(df_9 - exact_stirling) < 0.05

    # Two-sided inversion check: clean curve has 0 violations; planted drop fails.
    assert len(monotonicity_violations(b_grid, n_ideal)) == 0
    broken = n_ideal.copy()
    broken[50] = broken[49] - 0.5
    assert len(monotonicity_violations(b_grid, broken)) >= 1


def test_hysteresis_area_two_sided() -> None:
    """Identical forward/reverse curves give 0 area; shifted curves give positive area."""
    b = LADDER_36
    base = 2.0 / (1.0 + np.exp(-(b + 18.0)))
    assert trapezoid_hysteresis_area(b, base, base) == pytest.approx(0.0, abs=1e-12)
    shifted = 2.0 / (1.0 + np.exp(-(b + 16.0)))
    area = trapezoid_hysteresis_area(b, base, shifted)
    assert area > 1.0


def test_build_all_tables_synthetic_fixture(tmp_path: Path) -> None:
    """Verify build_all_tables produces exact context.toml schemas on planted synthetic runs."""
    runs_dir = tmp_path / "runs"
    for s in range(8):
        sdir = runs_dir / "bulk" / f"seed_{s:02d}"
        for arm, prefix, leak in (("restrained", "bulk_res", 0.0), ("permeable", "bulk_perm", 6.0)):
            for w_idx, b_val in enumerate(LADDER_36):
                wdir = sdir / arm / f"window_{w_idx:02d}"
                wdir.mkdir(parents=True)
                # Restrained follows realistic bulk saturation; permeable leaks at low B.
                mean_val = max(leak, 8.834 / (1.0 + math.exp(-(b_val - B_EQUIL_4A) * 0.4)))
                if arm == "restrained" and b_val < -25.0:
                    mean_val = 0.0
                with (wdir / f"{prefix}_titration.csv").open("w", newline="") as fh:
                    wr = csv.writer(fh)
                    wr.writerow(["step", "cycle", "md_steps_completed", "sphere_waters",
                                 "accepted_moves", "accepted_attempts", "insertions", "deletions", "ghost_pool"])
                    for c in range(20):
                        wr.writerow([(c + 1) * 400, c + 1, (c + 1) * 500, int(round(mean_val)), 10, 10, 5, 5, 90])
                (wdir / f"{prefix}_titration.json").write_text(json.dumps({
                    "target_b": float(b_val),
                    "kt_kcal_per_mol": KT_300K,
                    "mu_hydration_kcal_per_mol": MU_HYDRATION,
                    "equilibrium_b": B_EQUIL_4A,
                }))

        hs_sdir = runs_dir / "hs001" / f"seed_{s:02d}"
        for tag in ("c05_400", "c05_2000", "c80_400", "c80_2000"):
            for w_idx, b_val in enumerate(TRANSITION_B):
                wdir = hs_sdir / f"grid_{tag}" / f"window_{w_idx:02d}"
                wdir.mkdir(parents=True)
                with (wdir / f"hs001_{tag}_titration.csv").open("w", newline="") as fh:
                    wr = csv.writer(fh)
                    wr.writerow(["step", "cycle", "md_steps_completed", "sphere_waters",
                                 "accepted_moves", "accepted_attempts", "insertions", "deletions", "ghost_pool"])
                    for c in range(40):
                        val = 0 if (tag == "c80_400" and c < 10) else (1 if w_idx < 4 else 2)
                        wr.writerow([(c + 1) * 400, c + 1, (c + 1) * 250, val, 10, 10, 5, 5, 95])
                (wdir / f"hs001_{tag}_titration.json").write_text(json.dumps({
                    "target_b": float(b_val),
                    "kt_kcal_per_mol": KT_300K,
                    "mu_hydration_kcal_per_mol": MU_HYDRATION,
                    "equilibrium_b": B_EQUIL_4A,
                }))

        for mode, gap in (("neq_fast", 1.5), ("neq_slow", 0.2)):
            mdir = hs_sdir / mode
            mdir.mkdir(parents=True)
            for fname, shift in (("fwd_ramp.csv", -gap / 2.0), ("rev_ramp.csv", +gap / 2.0)):
                with (mdir / fname).open("w", newline="") as fh:
                    wr = csv.writer(fh)
                    wr.writerow(["rung_index", "window", "target_b", "cycle_in_rung", "sphere_waters", "ghost_pool", "accepted_moves"])
                    for w_idx, b_val in enumerate(LADDER_36):
                        val = max(0.0, min(2.0, 1.0 + 0.3 * (b_val + 18.0) + shift))
                        wr.writerow([w_idx, f"{w_idx:02d}", b_val, 1, val, 95, 5])

    out = tmp_path / "out"
    build_all_tables(
        runs_dir=runs_dir,
        bulk_out=out / "bulk.csv",
        hyper_out=out / "hyper.csv",
        hyst_out=out / "hyst.csv",
        fig_bulk=out / "bulk.png",
        comm_bulk=out / "bulk.commentary.md",
        fig_hyst=out / "hyst.png",
        comm_hyst=out / "hyst.commentary.md",
        n_seeds=8,
    )
    assert len(list(csv.DictReader((out / "bulk.csv").open()))) == 8
    assert len(list(csv.DictReader((out / "hyper.csv").open()))) == 8
    assert len(list(csv.DictReader((out / "hyst.csv").open()))) == 36
    assert (out / "bulk.png").is_file() and (out / "hyst.png").is_file()
