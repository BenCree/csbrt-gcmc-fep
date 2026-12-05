"""Analyse PLA15 water arms against the QM CCSD(T)/CBS reference."""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
import pandas as pd
from scipy import stats


def bootstrap_ci(x, y, func, n_boot=2000, seed=20260921):
    rng = np.random.default_rng(seed)
    n = len(x)
    vals = []
    for _ in range(n_boot):
        idx = rng.choice(n, size=n, replace=True)
        vals.append(func(x[idx], y[idx]))
    vals = np.array(vals)
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--scored", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()

    df = pd.read_csv(args.scored)
    y_true = df["reference_energy_kcal_mol"].values

    arms = [col.replace("_kcal_mol", "") for col in df.columns if col.endswith("_kcal_mol") and col != "reference_energy_kcal_mol"]

    rows = []
    lines = ["=== PLA15 WATER RESCORE ANALYSIS AGAINST CCSD(T)/CBS QM ==="]

    for arm in arms:
        col = f"{arm}_kcal_mol"
        if col not in df.columns or df[col].isna().any():
            continue
        y_pred = df[col].values

        r, _ = stats.pearsonr(y_pred, y_true)
        rho, _ = stats.spearmanr(y_pred, y_true)
        rmse = float(np.sqrt(np.mean((y_pred - y_true) ** 2)))
        mae = float(np.mean(np.abs(y_pred - y_true)))

        r_lo, r_hi = bootstrap_ci(y_pred, y_true, lambda a, b: stats.pearsonr(a, b)[0])
        rho_lo, rho_hi = bootstrap_ci(y_pred, y_true, lambda a, b: stats.spearmanr(a, b)[0])
        rmse_lo, rmse_hi = bootstrap_ci(y_pred, y_true, lambda a, b: float(np.sqrt(np.mean((a - b) ** 2))))

        row = {
            "arm": arm,
            "pearson_r": r,
            "r_ci_lo": r_lo,
            "r_ci_hi": r_hi,
            "spearman_rho": rho,
            "rho_ci_lo": rho_lo,
            "rho_ci_hi": rho_hi,
            "rmse": rmse,
            "rmse_ci_lo": rmse_lo,
            "rmse_ci_hi": rmse_hi,
            "mae": mae,
        }
        rows.append(row)
        lines.append(f"{arm:15s}: rho = {rho:.3f} [{rho_lo:.3f}, {rho_hi:.3f}] | "
                     f"r = {r:.3f} [{r_lo:.3f}, {r_hi:.3f}] | "
                     f"RMSE = {rmse:.2f} [{rmse_lo:.2f}, {rmse_hi:.2f}] kcal/mol | MAE = {mae:.2f}")

    # Paired comparisons against dry
    lines.append("\n=== PAIRED DIFFERENCES AGAINST DRY ===")
    for prefix in ("mace", "uma"):
        dry_col = f"{prefix}_dry_kcal_mol"
        if dry_col not in df.columns:
            continue
        y_dry = df[dry_col].values
        dry_rmse = float(np.sqrt(np.mean((y_dry - y_true) ** 2)))
        dry_rho, _ = stats.spearmanr(y_dry, y_true)

        for suffix in ("gcmc", "crystal", "random"):
            col = f"{prefix}_{suffix}_kcal_mol"
            if col not in df.columns:
                continue
            y_arm = df[col].values
            delta_sq = (y_arm - y_true) ** 2 - (y_dry - y_true) ** 2
            mean_delta_sq = float(np.mean(delta_sq))
            arm_rmse = float(np.sqrt(np.mean((y_arm - y_true) ** 2)))
            arm_rho, _ = stats.spearmanr(y_arm, y_true)
            lines.append(f"{prefix}_{suffix:7s} vs dry: delta_RMSE = {arm_rmse - dry_rmse:+.2f} kcal/mol | "
                         f"delta_rho = {arm_rho - dry_rho:+.3f} | "
                         f"mean delta(error^2) = {mean_delta_sq:+.1f}")

    pd.DataFrame(rows).to_csv(args.out, index=False)
    rep_text = "\n".join(lines) + "\n"
    print(rep_text)
    pathlib.Path(args.report).write_text(rep_text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
