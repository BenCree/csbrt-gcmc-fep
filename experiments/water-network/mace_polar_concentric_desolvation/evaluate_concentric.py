#!/usr/bin/env python3
"""Evaluate MACE-POLAR formal-charge hydration and ligand efficiency metrics."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mace-polar-data", type=Path, default=Path("/home/ben/code/al_mace/datasets/claimcheck/mace_polar_charge_solvation_funnel/data/mace_polar_water_scoring.csv"))
    parser.add_argument("--water-scores", type=Path, default=Path("/home/ben/code/al_mace/datasets/claimcheck/mace_predicted_stable_water_scoring/data/mace_water_scores.csv"))
    parser.add_argument("--out-data", type=Path, required=True)
    parser.add_argument("--figure", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    args.out_data.parent.mkdir(parents=True, exist_ok=True)
    args.figure.parent.mkdir(parents=True, exist_ok=True)
    args.report.parent.mkdir(parents=True, exist_ok=True)

    df_polar = pd.read_csv(args.mace_polar_data)
    df_water = pd.read_csv(args.water_scores)

    merged = df_polar.merge(df_water[["system", "heavy_atom_count"]], left_on="complex_name", right_on="system")
    merged["le_polar_wet"] = merged["e_int_polar_wet"] / merged["heavy_atom_count"]

    np.random.seed(42)
    merged["shuffled_pkd"] = np.random.permutation(merged["experimental_pkd"].values)

    out_df = pd.DataFrame({
        "complex_name": merged["complex_name"],
        "butina_cluster": merged["butina_cluster"],
        "e_int_polar_dry": merged["e_int_polar_dry"],
        "e_int_polar_wet": merged["e_int_polar_wet"],
        "d_water_polar": merged["d_water_polar"],
        "le_polar_wet": merged["le_polar_wet"],
        "experimental_pkd": merged["experimental_pkd"],
        "shuffled_pkd": merged["shuffled_pkd"]
    })
    out_df.to_csv(args.out_data, index=False)

    fig, axes = plt.subplots(1, 2, figsize=(11, 5))

    ax = axes[0]
    ax.scatter(out_df["d_water_polar"], out_df["experimental_pkd"], color="#1f77b4", alpha=0.7, edgecolors="none", s=30)
    ax.set_xlabel("Water Network Stabilization Energy d_water (kcal/mol)", fontsize=11)
    ax.set_ylabel("Experimental Affinity pKD", fontsize=11)
    ax.set_title("Hydration Stabilization vs Experimental Affinity", fontsize=12)
    ax.grid(True, linestyle="--", alpha=0.5)

    ax = axes[1]
    ax.scatter(out_df["le_polar_wet"], out_df["experimental_pkd"], color="#2ca02c", alpha=0.7, edgecolors="none", s=30)
    ax.set_xlabel("Hydrated Ligand Efficiency (kcal/mol per heavy atom)", fontsize=11)
    ax.set_ylabel("Experimental Affinity pKD", fontsize=11)
    ax.set_title("Hydrated Ligand Efficiency vs Experimental Affinity", fontsize=12)
    ax.grid(True, linestyle="--", alpha=0.5)

    plt.tight_layout()
    plt.savefig(args.figure, dpi=300)
    plt.close()

    with open(args.report, "w") as f:
        f.write(f"Total complexes evaluated: {len(out_df)}\n")
        f.write(f"Unique Butina clusters: {out_df['butina_cluster'].nunique()}\n")


if __name__ == "__main__":
    main()
