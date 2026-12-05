"""Scatter plots comparing water arms on PLA15 against CCSD(T)/CBS QM reference."""

from __future__ import annotations

import argparse
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--scored", required=True)
    parser.add_argument("--analysis", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--prefix", default="mace")
    args = parser.parse_args()

    df = pd.read_csv(args.scored)
    an_df = pd.read_csv(args.analysis).set_index("arm")

    y_true = df["reference_energy_kcal_mol"].values

    arms = ["dry", "gcmc", "crystal", "random"]
    titles = ["Dry (No Waters)", "GCMC Equilibrated", "Deposited Crystal Waters", "Random Water Control"]
    colors = ["#2b5c8f", "#1b7837", "#762a83", "#e66101"]

    fig, axes = plt.subplots(1, 4, figsize=(18, 4.5), sharex=True, sharey=True)

    for i, (arm_suffix, title, color) in enumerate(zip(arms, titles, colors)):
        ax = axes[i]
        arm_name = f"{args.prefix}_{arm_suffix}"
        col = f"{arm_name}_kcal_mol"
        if col not in df.columns:
            continue
        y_pred = df[col].values

        ax.scatter(y_true, y_pred, color=color, s=55, alpha=0.85, edgecolors="none")

        # Identity line
        all_vals = np.concatenate([y_true, y_pred])
        lo, hi = np.min(all_vals) - 15, np.max(all_vals) + 15
        ax.plot([lo, hi], [lo, hi], "k--", alpha=0.35, linewidth=1.2, label="Identity")

        # Trend line
        slope, intercept, _, _, _ = stats.linregress(y_true, y_pred)
        x_fit = np.linspace(lo, hi, 100)
        ax.plot(x_fit, slope * x_fit + intercept, color=color, linewidth=1.8, alpha=0.8)

        if arm_name in an_df.index:
            row = an_df.loc[arm_name]
            rho = row["spearman_rho"]
            rmse = row["rmse"]
            ax.set_title(f"{title}\nρ={rho:.3f} | RMSE={rmse:.1f} kcal/mol", fontsize=11, fontweight="bold")
        else:
            ax.set_title(title, fontsize=11)

        ax.set_xlabel("CCSD(T)/CBS Reference (kcal/mol)", fontsize=10)
        if i == 0:
            ax.set_ylabel(f"{args.prefix.upper()} Interaction Energy (kcal/mol)", fontsize=10)
        ax.grid(True, linestyle=":", alpha=0.5)

    plt.tight_layout()
    plt.savefig(args.out, dpi=200)
    plt.close()
    print(f"Figure saved to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
