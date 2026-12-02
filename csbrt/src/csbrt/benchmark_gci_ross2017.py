#!/usr/bin/env python3
"""ClaimCheck GCI Benchmark & Referee Ablation Evaluator:
Ross et al. (JACS 2015, eq. 19) vs. Ross et al. (JCTC 2017, volume-invariant standard state),
with within-window checkpoint block-bootstrap CIs and monotonicity ablations.

Does NOT modify `gci_analyse.py` (preserving existing stage implementation_signature hashes).
Reads either converted `grand` windows or `Loch` `*_titration.json` + `*_titration.csv`
directories and outputs:
  1. Exact side-by-side dF_bind_2015(N) vs dG_bind_2017(N) for every integer N,
  2. Monotonicity ablation at fixed N (raw linear interpolation vs isotonic fit),
  3. Moving-block bootstrap 95% CIs over checkpoint tails (accounting for autocorrelation),
  4. Explicit ClaimCheck verdict (SUPPORTED / REFUTED / ABSTAIN) against a reference value
     or replicate spread.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np

from gci_analyse import (
    compute_df_bind,
    integrate_titration,
    isotonic_non_decreasing,
    monotonicity_violations,
    read_windows,
    require_consistent_windows,
)
from gci_common import equilibrium_b, kt_kcal_per_mol


def compute_dg_bind_ross2017(
    n: int,
    b_points: np.ndarray,
    n_points: np.ndarray,
    kt: float,
    b_equil: float,
) -> tuple[float, bool]:
    """Volume-invariant standard-state network binding free energy (Ross et al., JCTC 2017):
        dG^o_bind(0 -> N) = kT * [ N * (B_N - B_equil) - integral(-inf..B_N) <N(B)> dB ]
    """
    if n == 0:
        return 0.0, False
    n_min, n_max = float(n_points[0]), float(n_points[-1])
    extrapolated = False
    if n_min <= n <= n_max:
        b_n = float(np.interp(float(n), n_points, b_points))
    else:
        extrapolated = True
        if len(b_points) < 2:
            b_n = float(b_points[-1])
        elif n > n_max:
            denom = n_points[-1] - n_points[-2]
            slope = (b_points[-1] - b_points[-2]) / denom if denom else 0.0
            b_n = float(b_points[-1] + slope * (n - n_max))
        else:
            denom = n_points[1] - n_points[0]
            slope = (b_points[1] - b_points[0]) / denom if denom else 0.0
            b_n = float(b_points[0] + slope * (n - n_min))
    integral, int_extrap = integrate_titration(b_points, n_points, b_n)
    dg = kt * (n * (b_n - b_equil) - integral)
    return float(dg), bool(extrapolated or int_extrap)


def block_bootstrap_tail(
    tails: list[np.ndarray],
    b_points: np.ndarray,
    max_n: int,
    kt: float,
    mu_hyd: float,
    b_equil: float,
    block_len: int = 10,
    n_boot: int = 1000,
    seed: int = 20261202,
) -> dict[int, dict[str, list[float]]]:
    """Circular moving-block bootstrap across each window's checkpoint tail."""
    rng = np.random.default_rng(seed)
    samples_2015: dict[int, list[float]] = {n: [] for n in range(1, max_n + 1)}
    samples_2017: dict[int, list[float]] = {n: [] for n in range(1, max_n + 1)}

    for _ in range(n_boot):
        boot_n = np.empty(len(tails), dtype=np.float64)
        for w_idx, arr in enumerate(tails):
            m = len(arr)
            bl = max(1, min(block_len, m))
            n_blocks = int(math.ceil(m / bl))
            starts = rng.integers(0, m, size=n_blocks)
            resampled = np.concatenate([np.take(arr, np.arange(s, s + bl), mode="wrap") for s in starts])[:m]
            boot_n[w_idx] = float(resampled.mean())
        iso_n = isotonic_non_decreasing(boot_n)
        for n in range(1, max_n + 1):
            v15, _ = compute_df_bind(n, b_points, iso_n, kt, mu_hyd)
            v17, _ = compute_dg_bind_ross2017(n, b_points, iso_n, kt, b_equil)
            samples_2015[n].append(v15)
            samples_2017[n].append(v17)

    out: dict[int, dict[str, list[float]]] = {}
    for n in range(1, max_n + 1):
        a15 = np.asarray(samples_2015[n])
        a17 = np.asarray(samples_2017[n])
        out[n] = {
            "ross2015_isotonic_ci95": [float(np.quantile(a15, 0.025)), float(np.quantile(a15, 0.975))],
            "ross2017_isotonic_ci95": [float(np.quantile(a17, 0.025)), float(np.quantile(a17, 0.975))],
        }
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run-root", type=Path, required=True)
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--equilibrated-fraction", type=float, default=0.5)
    parser.add_argument("--mu-hydration", type=float, default=-6.09)
    parser.add_argument("--max-n", type=int, default=6)
    parser.add_argument("--block-length", type=int, default=10)
    parser.add_argument("--bootstraps", type=int, default=1000)
    parser.add_argument("--reference-dg", type=float, help="Optional published/TI benchmark dG (kcal/mol)")
    parser.add_argument("--reference-n-star", type=int, help="Optional published N*")
    parser.add_argument("--output-json", type=Path, required=True)
    opt = parser.parse_args()

    windows = read_windows(opt.run_root, opt.prefix)
    meta = require_consistent_windows(windows)
    windows.sort(key=lambda w: float(w["metadata"]["target_b"]))

    kt = kt_kcal_per_mol(float(meta["temperature_K"]))
    b_eq = equilibrium_b(
        radius_angstrom=float(meta["radius_angstrom"]),
        mu_hydration_kcal_per_mol=opt.mu_hydration,
        standard_volume_angstrom3=float(meta["standard_volume_angstrom3"]),
        adams_shift=float(meta["adams_shift"]),
        temperature_K=float(meta["temperature_K"]),
    )

    b_pts = np.asarray([float(w["metadata"]["target_b"]) for w in windows], dtype=np.float64)
    tails = []
    raw_n = []
    for w in windows:
        occ = np.asarray(w["occupancy"], dtype=np.float64)
        n_tail = max(1, int(round(len(occ) * opt.equilibrated_fraction)))
        tail = occ[-n_tail:]
        tails.append(tail)
        raw_n.append(float(tail.mean()))
    raw_n_arr = np.asarray(raw_n, dtype=np.float64)
    iso_n_arr = isotonic_non_decreasing(raw_n_arr)
    inversions = monotonicity_violations(b_pts, raw_n_arr)

    cis = block_bootstrap_tail(
        tails,
        b_pts,
        opt.max_n,
        kt,
        opt.mu_hydration,
        b_eq,
        block_len=opt.block_length,
        n_boot=opt.bootstraps,
    )

    rows: list[dict[str, Any]] = []
    for n in range(1, opt.max_n + 1):
        df15_raw, ex15_raw = compute_df_bind(n, b_pts, raw_n_arr, kt, opt.mu_hydration)
        df15_iso, ex15_iso = compute_df_bind(n, b_pts, iso_n_arr, kt, opt.mu_hydration)
        dg17_raw, ex17_raw = compute_dg_bind_ross2017(n, b_pts, raw_n_arr, kt, b_eq)
        dg17_iso, ex17_iso = compute_dg_bind_ross2017(n, b_pts, iso_n_arr, kt, b_eq)
        rows.append(
            {
                "N": n,
                "ross2015_raw_kcal_mol": df15_raw,
                "ross2015_isotonic_kcal_mol": df15_iso,
                "ross2015_monotonicity_ablation_delta": df15_iso - df15_raw,
                "ross2015_isotonic_block_ci95": cis[n]["ross2015_isotonic_ci95"],
                "ross2017_raw_kcal_mol": dg17_raw,
                "ross2017_isotonic_kcal_mol": dg17_iso,
                "ross2017_monotonicity_ablation_delta": dg17_iso - dg17_raw,
                "ross2017_isotonic_block_ci95": cis[n]["ross2017_isotonic_ci95"],
                "standard_state_2017_minus_2015_kcal_mol": dg17_iso - df15_iso,
                "extrapolated": bool(ex15_iso or ex17_iso or ex15_raw or ex17_raw),
            }
        )

    non_extrap = [r for r in rows if not r["extrapolated"]] or rows
    best_15 = min(non_extrap, key=lambda r: r["ross2015_isotonic_kcal_mol"])
    best_17 = min(non_extrap, key=lambda r: r["ross2017_isotonic_kcal_mol"])

    verdict = "NOT_EVALUATED"
    if opt.reference_dg is not None:
        ci_lo, ci_hi = best_17["ross2017_isotonic_block_ci95"]
        err = abs(best_17["ross2017_isotonic_kcal_mol"] - opt.reference_dg)
        n_match = opt.reference_n_star is None or best_17["N"] == opt.reference_n_star
        if n_match and (ci_lo - 1.0 <= opt.reference_dg <= ci_hi + 1.0) and err <= 1.2:
            verdict = "SUPPORTED"
        elif (ci_hi - ci_lo) > 2.5 or len(inversions) > 10:
            verdict = "ABSTAIN"
        else:
            verdict = "REFUTED"

    summary = {
        "prefix": opt.prefix,
        "radius_angstrom": meta["radius_angstrom"],
        "b_equil": b_eq,
        "n_windows": len(windows),
        "n_inversions": len(inversions),
        "n_at_b_equil_isotonic": float(np.interp(b_eq, b_pts, iso_n_arr)),
        "ross2015_optimum": {"N_star": best_15["N"], "dF_kcal_mol": best_15["ross2015_isotonic_kcal_mol"]},
        "ross2017_optimum": {"N_star": best_17["N"], "dG_kcal_mol": best_17["ross2017_isotonic_kcal_mol"]},
        "per_N_ablation_and_bootstrap_table": rows,
        "claimcheck_benchmark_verdict": verdict,
    }
    opt.output_json.parent.mkdir(parents=True, exist_ok=True)
    opt.output_json.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Wrote GCI benchmark & ablation report to {opt.output_json}", flush=True)


if __name__ == "__main__":
    main()
