#!/usr/bin/env python3
"""Build claimcheck CSV tables and Nature-style figures from thira GCI calibration runs."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys
from typing import Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from pymbar import timeseries

sys.path.insert(0, str(Path(__file__).resolve().parent / "csbrt"))
from gci_analyse import (  # noqa: E402
    compute_df_bind,
    isotonic_non_decreasing,
    monotonicity_violations,
)


LADDER_36 = np.array([
    -30.0, -28.5, -27.0, -25.5, -24.0, -22.5, -22.0, -21.5, -21.0, -20.5, -20.0, -19.5,
    -19.0, -18.5, -18.0, -17.75, -17.5, -17.25, -17.125, -17.0, -16.75, -16.5,
    -16.25, -16.0, -15.5, -15.0, -14.5, -14.0, -13.5, -13.0, -11.5, -10.0, -8.5, -7.0,
    -5.5, -4.0,
], dtype=float)
TRANSITION_B = np.array([-20.5, -19.5, -18.5, -17.75, -17.25, -16.75, -16.0, -15.0], dtype=float)
MU_HYDRATION = -6.09
KT_300K = 0.596161172  # k_B * 300 K in kcal/mol (matches gci_common.kt_kcal_per_mol)
B_EQUIL_4A = -8.037067


def detect_equilibration_safe(series: np.ndarray) -> tuple[int, float, float]:
    """Run Chodera pymbar.timeseries.detect_equilibration safely on integer/constant series."""
    arr = np.asarray(series, dtype=float)
    if arr.size < 4:
        return 0, 1.0, float(arr.size)
    if float(np.std(arr)) < 1.0e-12:
        return 0, 1.0, float(arr.size)
    detect_fn = getattr(timeseries, "detect_equilibration", None) or getattr(
        timeseries, "detectEquilibration"
    )
    t0, g, neff = detect_fn(arr)
    t0 = int(max(0, min(t0, arr.size - 2)))
    g = float(max(1.0, g))
    neff = float(max(1.0, neff))
    return t0, g, neff


def _read_titration_series(window_dir: Path, prefix: str) -> tuple[np.ndarray, dict]:
    meta = json.loads((window_dir / f"{prefix}_titration.json").read_text())
    with (window_dir / f"{prefix}_titration.csv").open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    occ = np.array([float(r["sphere_waters"]) for r in rows], dtype=float)
    return occ, meta


def analyse_bulk_arm(arm_dir: Path, prefix: str) -> dict[str, object]:
    """Read 36 bulk windows and compute low-B leak, <N(B_equil)>, N*, and dG_bind(N*)."""
    b_vals = []
    mean_vals = []
    sem_vals = []
    kt = KT_300K
    mu_hyd = MU_HYDRATION
    b_equil = B_EQUIL_4A
    for w in range(36):
        occ, meta = _read_titration_series(arm_dir / f"window_{w:02d}", prefix)
        kt = float(meta["kt_kcal_per_mol"])
        mu_hyd = float(meta["mu_hydration_kcal_per_mol"])
        b_equil = float(meta["equilibrium_b"])
        # Use second half (last 50%) for stationary bulk estimate.
        tail = occ[len(occ) // 2 :]
        b_vals.append(float(meta["target_b"]))
        post_md = meta.get("mean_n_post_md_last_half")
        mean_val = float(post_md) if post_md is not None else float(np.mean(tail))
        mean_vals.append(mean_val)
        sem_vals.append(float(np.std(tail) / math.sqrt(len(tail))))

    b_arr = np.asarray(b_vals, dtype=float)
    n_arr = np.asarray(mean_vals, dtype=float)
    order = np.argsort(b_arr)
    b_arr = b_arr[order]
    n_arr = n_arr[order]
    sem_arr = np.asarray(sem_vals, dtype=float)[order]

    low_b_mean = float(np.mean(n_arr[:3]))  # B = -30, -28.5, -27
    n_fit = isotonic_non_decreasing(n_arr)
    n_at_equil = float(np.interp(b_equil, b_arr, n_fit))
    max_n = max(1, int(round(n_at_equil))) + 3
    dfs = []
    for n in range(0, max_n + 1):
        df, _ = compute_df_bind(n, b_arr, n_fit, kt, mu_hyd)
        dfs.append((n, df))
    best_n, best_df = min(dfs, key=lambda pair: pair[1])
    return {
        "b": b_arr,
        "mean_n": n_arr,
        "sem_n": sem_arr,
        "low_b_mean_n": low_b_mean,
        "n_at_bequil": n_at_equil,
        "n_star": int(best_n),
        "dg_bind_kcal": float(best_df),
        "inversions": len(monotonicity_violations(b_arr, n_arr)),
    }


def analyse_transition_protocol(proto_dir: Path, prefix: str, md_ps_per_cycle: float) -> dict[str, object]:
    """Compute Chodera Neff, t0_ps, truncation shift, and monotonicity across 8 transition windows."""
    b_list = []
    full_means = []
    trunc_means = []
    neffs = []
    t0_ps_list = []
    for w in range(8):
        occ, meta = _read_titration_series(proto_dir / f"window_{w:02d}", prefix)
        t0, _, neff = detect_equilibration_safe(occ)
        b_list.append(float(meta["target_b"]))
        full_means.append(float(np.mean(occ)))
        trunc_means.append(float(np.mean(occ[t0:])))
        neffs.append(float(neff))
        t0_ps_list.append(float(t0) * float(md_ps_per_cycle))

    order = np.argsort(b_list)
    trunc_sorted = np.asarray(trunc_means, dtype=float)[order]
    full_sorted = np.asarray(full_means, dtype=float)[order]
    n_pairs = len(trunc_sorted) - 1
    monotone_ok = sum(
        1 for i in range(n_pairs) if trunc_sorted[i + 1] >= trunc_sorted[i] - 0.10
    )
    return {
        "monotone_frac": float(monotone_ok / n_pairs),
        "neff_mean": float(np.mean(neffs)),
        "t0_ps_mean": float(np.mean(t0_ps_list)),
        "trunc_shift_waters": float(np.mean(np.abs(full_sorted - trunc_sorted))),
    }


def _read_ramp_means(csv_path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Return (sorted_b, mean_n_per_window) from a continuous ramp CSV."""
    by_win: dict[int, list[float]] = {}
    b_by_win: dict[int, float] = {}
    with csv_path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            w = int(row["window"])
            b_by_win[w] = float(row["target_b"])
            by_win.setdefault(w, []).append(float(row["sphere_waters"]))
    wins = sorted(by_win)
    b_arr = np.array([b_by_win[w] for w in wins], dtype=float)
    n_arr = np.array([float(np.mean(by_win[w])) for w in wins], dtype=float)
    return b_arr, n_arr


def trapezoid_hysteresis_area(b_arr: np.ndarray, fwd_n: np.ndarray, rev_n: np.ndarray) -> float:
    """Return trapezoid integral of |N_fwd(B) - N_rev(B)| dB over sorted B."""
    order = np.argsort(b_arr)
    b_s = np.asarray(b_arr, dtype=float)[order]
    gap = np.abs(np.asarray(fwd_n, dtype=float)[order] - np.asarray(rev_n, dtype=float)[order])
    trap = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    return float(trap(gap, b_s))


def _style_nature_ax(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.6)
    ax.spines["bottom"].set_linewidth(0.6)
    ax.tick_params(axis="both", which="major", labelsize=6.5, width=0.6, length=3.0)
    ax.minorticks_off()


def plot_bulk_known_good(
    *,
    b_arr: np.ndarray,
    res_curves: np.ndarray,
    perm_curves: np.ndarray,
    fig_path: Path,
    commentary_path: Path,
) -> None:
    """Plot bulk TIP3P restrained vs permeable titration curves (Nature style, zero canvas clutter)."""
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans"]})
    fig, ax = plt.subplots(figsize=(183.0 / 25.4, 82.0 / 25.4), dpi=300)

    res_mean = np.mean(res_curves, axis=0)
    res_sd = np.std(res_curves, axis=0, ddof=1) if res_curves.shape[0] > 1 else np.zeros_like(res_mean)
    perm_mean = np.mean(perm_curves, axis=0)
    perm_sd = np.std(perm_curves, axis=0, ddof=1) if perm_curves.shape[0] > 1 else np.zeros_like(perm_mean)

    ax.errorbar(
        b_arr, res_mean, yerr=res_sd, fmt="o-", ms=3.0, lw=0.7, elinewidth=0.6, capsize=1.5,
        color="#1b7837", label="Restrained impermeable 4.0 A sphere",
    )
    ax.errorbar(
        b_arr, perm_mean, yerr=perm_sd, fmt="s--", ms=3.0, lw=0.7, elinewidth=0.6, capsize=1.5,
        color="#762a83", label="Unrestrained permeable 4.0 A sphere",
    )
    ax.axvline(B_EQUIL_4A, color="#555555", ls=":", lw=0.6, label="B_equil = -8.037")
    ax.set_xlabel("Adams parameter B (dimensionless)", fontsize=7)
    ax.set_ylabel("Sphere occupancy <N> (waters)", fontsize=7)
    ax.legend(frameon=False, fontsize=6.5, loc="upper left")
    _style_nature_ax(ax)
    fig.tight_layout()
    fig.savefig(fig_path, dpi=300)
    plt.close(fig)

    commentary_path.write_text(
        "# Bulk TIP3P 4.0 A Sphere Known-Good Titration\n\n"
        f"**System:** Cubic 30 A pure TIP3P water box at 300 K (`radius = 4.0 A`, `num_ghost_waters = 100`, `V_0 = 30.345 A^3`, `mu'_sol = -6.09 kcal/mol`).\n\n"
        f"**Cohort:** {res_curves.shape[0]} independent random seeds across 36 Adams B rungs (-30 to -4).\n\n"
        "**Marks and lines:** Green filled circles with solid line show the seed-mean occupancy of the restrained impermeable sphere (outer wall excluding bulk waters at r >= 4.05 A, inner wall confining GCMC pool waters at r <= 3.90 A). Purple squares with dashed line show the unrestrained permeable sphere without boundary walls. Vertical dotted grey line marks bulk TIP3P equilibrium B_equil = -8.037 (theoretical occupancy 8.834 waters). Error bars show +/- 1 SD across the 8 independent seeds.\n",
        encoding="utf-8",
    )


def plot_hysteresis_ramps(
    *,
    b_arr: np.ndarray,
    fast_fwd: np.ndarray,
    fast_rev: np.ndarray,
    slow_fwd: np.ndarray,
    slow_rev: np.ndarray,
    fig_path: Path,
    commentary_path: Path,
) -> None:
    """Plot EV-A71 2A HS001 forward vs reverse B(t) hysteresis (Nature style, zero canvas clutter)."""
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans"]})
    fig, ax = plt.subplots(figsize=(183.0 / 25.4, 82.0 / 25.4), dpi=300)

    ax.plot(b_arr, np.mean(fast_fwd, axis=0), "o-", ms=2.6, lw=0.7, color="#d95f02", label="Fast forward (5 cyc/rung)")
    ax.plot(b_arr, np.mean(fast_rev, axis=0), "o--", ms=2.6, lw=0.7, color="#d95f02", alpha=0.65, label="Fast reverse (5 cyc/rung)")
    ax.plot(b_arr, np.mean(slow_fwd, axis=0), "s-", ms=2.6, lw=0.7, color="#1f78b4", label="Slow forward (25 cyc/rung)")
    ax.plot(b_arr, np.mean(slow_rev, axis=0), "s--", ms=2.6, lw=0.7, color="#1f78b4", alpha=0.65, label="Slow reverse (25 cyc/rung)")

    ax.set_xlabel("Adams parameter B (dimensionless)", fontsize=7)
    ax.set_ylabel("Sphere occupancy <N> (waters)", fontsize=7)
    ax.legend(frameon=False, fontsize=6.5, loc="upper left")
    _style_nature_ax(ax)
    fig.tight_layout()
    fig.savefig(fig_path, dpi=300)
    plt.close(fig)

    commentary_path.write_text(
        "# EV-A71 2A HS001 Bidirectional B(t) Switching Hysteresis\n\n"
        f"**System:** EV-A71 2A x7259a bound complex (`ev71_2a_x7259a_uvt2`) with a 4.0 A GCMC sphere at site HS001 (13.7307, 35.1863, 42.4111 A).\n\n"
        f"**Cohort:** {fast_fwd.shape[0]} independent random seeds across 36 Adams B rungs (-30 to -4).\n\n"
        "**Marks and lines:** Orange curves show fast continuous switching (5 cycles/rung, 400 GCMC attempts + 4.0 ps MD per cycle) in forward (-30 -> -4, solid circles) and reverse (-4 -> -30, dashed circles) directions. Blue curves show slow continuous switching (25 cycles/rung) in forward (solid squares) and reverse (dashed squares) directions. Each point is the seed-mean occupancy at that rung.\n",
        encoding="utf-8",
    )


def build_all_tables(
    *,
    runs_dir: Path,
    bulk_out: Path,
    hyper_out: Path,
    hyst_out: Path,
    fig_bulk: Path,
    comm_bulk: Path,
    fig_hyst: Path,
    comm_hyst: Path,
    n_seeds: int = 8,
) -> None:
    """Aggregate raw thira outputs into the 3 claimcheck CSV datasets and 2 figures."""
    bulk_dir = runs_dir / "bulk"
    hs_dir = runs_dir / "hs001"

    bulk_rows = []
    res_curves = []
    perm_curves = []
    b_ref = LADDER_36
    for s in range(n_seeds):
        seed_id = f"seed_{s:02d}"
        sdir = bulk_dir / seed_id
        res = analyse_bulk_arm(sdir / "restrained", "bulk_res")
        perm = analyse_bulk_arm(sdir / "permeable", "bulk_perm")
        b_ref = res["b"]
        res_curves.append(res["mean_n"])
        perm_curves.append(perm["mean_n"])

        abs_dg_ok = int(abs(float(res["dg_bind_kcal"])) <= 1.5)
        leak_ok = int(float(res["low_b_mean_n"]) <= 0.10)
        nequil_ok = int(7.5 <= float(res["n_at_bequil"]) <= 10.2)
        perm_leak_ok = int(float(perm["low_b_mean_n"]) > 0.50)

        bulk_rows.append({
            "seed_id": seed_id,
            "restrained_dg_bind_kcal": f"{res['dg_bind_kcal']:.6f}",
            "restrained_dg_copy_kcal": f"{res['dg_bind_kcal']:.6f}",
            "restrained_abs_dg_le_1p5": abs_dg_ok,
            "restrained_low_b_mean_n": f"{res['low_b_mean_n']:.6f}",
            "restrained_leak_le_0p10": leak_ok,
            "restrained_n_at_bequil": f"{res['n_at_bequil']:.6f}",
            "restrained_nequil_in_band": nequil_ok,
            "restrained_n_star": int(res["n_star"]),
            "permeable_low_b_mean_n": f"{perm['low_b_mean_n']:.6f}",
            "permeable_leak_gt_0p50": perm_leak_ok,
            "permeable_minus_restrained_low_b": f"{perm['low_b_mean_n'] - res['low_b_mean_n']:.6f}",
            "const_one": 1,
        })

    bulk_out.parent.mkdir(parents=True, exist_ok=True)
    with bulk_out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(bulk_rows[0].keys()))
        writer.writeheader()
        writer.writerows(bulk_rows)

    hyper_rows = []
    fast_fwd_mat = []
    fast_rev_mat = []
    slow_fwd_mat = []
    slow_rev_mat = []
    ramp_b = LADDER_36

    for s in range(n_seeds):
        seed_id = f"seed_{s:02d}"
        sdir = hs_dir / seed_id
        c05_400 = analyse_transition_protocol(sdir / "grid_c05_400", "hs001_c05_400", 0.5)
        c05_2000 = analyse_transition_protocol(sdir / "grid_c05_2000", "hs001_c05_2000", 0.5)
        c80_400 = analyse_transition_protocol(sdir / "grid_c80_400", "hs001_c80_400", 8.0)
        c80_2000 = analyse_transition_protocol(sdir / "grid_c80_2000", "hs001_c80_2000", 8.0)

        b_f, f_fwd = _read_ramp_means(sdir / "neq_fast" / "fwd_ramp.csv")
        _, f_rev = _read_ramp_means(sdir / "neq_fast" / "rev_ramp.csv")
        _, s_fwd = _read_ramp_means(sdir / "neq_slow" / "fwd_ramp.csv")
        _, s_rev = _read_ramp_means(sdir / "neq_slow" / "rev_ramp.csv")
        ramp_b = b_f
        fast_fwd_mat.append(f_fwd)
        fast_rev_mat.append(f_rev)
        slow_fwd_mat.append(s_fwd)
        slow_rev_mat.append(s_rev)

        fast_area = trapezoid_hysteresis_area(b_f, f_fwd, f_rev)
        slow_area = trapezoid_hysteresis_area(b_f, s_fwd, s_rev)
        fast_gaps = np.abs(f_fwd - f_rev)
        slow_gaps = np.abs(s_fwd - s_rev)

        hyper_rows.append({
            "seed_id": seed_id,
            "c05_400_monotone_frac": f"{c05_400['monotone_frac']:.6f}",
            "c05_2000_monotone_frac": f"{c05_2000['monotone_frac']:.6f}",
            "c80_400_monotone_frac": f"{c80_400['monotone_frac']:.6f}",
            "c80_2000_monotone_frac": f"{c80_2000['monotone_frac']:.6f}",
            "c05_400_neff_mean": f"{c05_400['neff_mean']:.6f}",
            "c05_2000_neff_mean": f"{c05_2000['neff_mean']:.6f}",
            "c80_400_neff_mean": f"{c80_400['neff_mean']:.6f}",
            "c80_2000_neff_mean": f"{c80_2000['neff_mean']:.6f}",
            "c80_400_t0_ps_mean": f"{c80_400['t0_ps_mean']:.6f}",
            "c80_2000_t0_ps_mean": f"{c80_2000['t0_ps_mean']:.6f}",
            "c80_400_minus_c05_400_neff": f"{c80_400['neff_mean'] - c05_400['neff_mean']:.6f}",
            "c80_2000_minus_c80_400_neff": f"{c80_2000['neff_mean'] - c80_400['neff_mean']:.6f}",
            "c80_2000_minus_c05_400_neff": f"{c80_2000['neff_mean'] - c05_400['neff_mean']:.6f}",
            "c80_400_trunc_shift_waters": f"{c80_400['trunc_shift_waters']:.6f}",
            "neq_fast_hyst_area": f"{fast_area:.6f}",
            "neq_slow_hyst_area": f"{slow_area:.6f}",
            "neq_fast_minus_slow_area": f"{fast_area - slow_area:.6f}",
            "neq_slow_lt_fast": int(slow_area < fast_area),
            "neq_fast_mean_gap": f"{float(np.mean(fast_gaps)):.6f}",
            "neq_slow_mean_gap": f"{float(np.mean(slow_gaps)):.6f}",
            "neq_slow_max_gap": f"{float(np.max(slow_gaps)):.6f}",
        })

    hyper_out.parent.mkdir(parents=True, exist_ok=True)
    with hyper_out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(hyper_rows[0].keys()))
        writer.writeheader()
        writer.writerows(hyper_rows)

    ff_arr = np.asarray(fast_fwd_mat, dtype=float)
    fr_arr = np.asarray(fast_rev_mat, dtype=float)
    sf_arr = np.asarray(slow_fwd_mat, dtype=float)
    sr_arr = np.asarray(slow_rev_mat, dtype=float)

    ff_mean = np.mean(ff_arr, axis=0)
    fr_mean = np.mean(fr_arr, axis=0)
    sf_mean = np.mean(sf_arr, axis=0)
    sr_mean = np.mean(sr_arr, axis=0)
    rng = np.random.default_rng(20261205)
    shuffled_ff = rng.permutation(ff_mean)

    hyst_rows = []
    for w_idx in range(len(ramp_b)):
        f_gap = abs(float(ff_mean[w_idx] - fr_mean[w_idx]))
        s_gap = abs(float(sf_mean[w_idx] - sr_mean[w_idx]))
        hyst_rows.append({
            "window": f"{w_idx:02d}",
            "target_b": f"{float(ramp_b[w_idx]):.6g}",
            "fast_fwd_mean_n": f"{float(ff_mean[w_idx]):.6f}",
            "fast_rev_mean_n": f"{float(fr_mean[w_idx]):.6f}",
            "fast_abs_gap_n": f"{f_gap:.6f}",
            "slow_fwd_mean_n": f"{float(sf_mean[w_idx]):.6f}",
            "slow_rev_mean_n": f"{float(sr_mean[w_idx]):.6f}",
            "slow_abs_gap_n": f"{s_gap:.6f}",
            "fast_minus_slow_gap_n": f"{f_gap - s_gap:.6f}",
            "slow_lt_fast_gap": int(s_gap < f_gap),
            "shuffled_fast_fwd_n": f"{float(shuffled_ff[w_idx]):.6f}",
            "const_one": 1,
        })

    hyst_out.parent.mkdir(parents=True, exist_ok=True)
    with hyst_out.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(hyst_rows[0].keys()))
        writer.writeheader()
        writer.writerows(hyst_rows)

    fig_bulk.parent.mkdir(parents=True, exist_ok=True)
    plot_bulk_known_good(
        b_arr=b_ref,
        res_curves=np.asarray(res_curves, dtype=float),
        perm_curves=np.asarray(perm_curves, dtype=float),
        fig_path=fig_bulk,
        commentary_path=comm_bulk,
    )
    plot_hysteresis_ramps(
        b_arr=ramp_b,
        fast_fwd=ff_arr,
        fast_rev=fr_arr,
        slow_fwd=sf_arr,
        slow_rev=sr_arr,
        fig_path=fig_hyst,
        commentary_path=comm_hyst,
    )


def main(argv: Sequence[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs-dir", type=Path, required=True)
    ap.add_argument("--bulk-out", type=Path, required=True)
    ap.add_argument("--hyper-out", type=Path, required=True)
    ap.add_argument("--hyst-out", type=Path, required=True)
    ap.add_argument("--fig-bulk", type=Path, required=True)
    ap.add_argument("--comm-bulk", type=Path, required=True)
    ap.add_argument("--fig-hyst", type=Path, required=True)
    ap.add_argument("--comm-hyst", type=Path, required=True)
    ap.add_argument("--n-seeds", type=int, default=8)
    args = ap.parse_args(argv)

    build_all_tables(
        runs_dir=args.runs_dir,
        bulk_out=args.bulk_out,
        hyper_out=args.hyper_out,
        hyst_out=args.hyst_out,
        fig_bulk=args.fig_bulk,
        comm_bulk=args.comm_bulk,
        fig_hyst=args.fig_hyst,
        comm_hyst=args.comm_hyst,
        n_seeds=args.n_seeds,
    )


if __name__ == "__main__":
    main()
