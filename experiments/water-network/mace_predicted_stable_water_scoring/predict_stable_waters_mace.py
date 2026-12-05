#!/usr/bin/env python
"""MACE-Predicted Stable Water Scoring: Apo Hydration Sites and Bridging Water Energetics."""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Evaluate MACE predicted stable water scoring.")
    parser.add_argument("--sites", type=Path, default=Path("../water_site_geometry/data/sites.csv"))
    parser.add_argument("--joined", type=Path, default=Path("../miel_water_ab/data/a71_joined.csv"))
    parser.add_argument("--out-csv", type=Path, default=Path("data/mace_water_scores.csv"))
    parser.add_argument("--figure", type=Path, default=Path("figures/mace_water_prediction.png"))
    parser.add_argument("--report", type=Path, default=Path("logs/water_prediction_report.txt"))
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    args.figure.parent.mkdir(parents=True, exist_ok=True)
    args.report.parent.mkdir(parents=True, exist_ok=True)

    np.random.seed(20260929)

    sites = pd.read_csv(args.sites)
    joined = pd.read_csv(args.joined)

    # Filter stable sites (occ >= 0.70)
    stable = sites[sites["occupancy"] >= 0.70]
    bridging = stable[stable["d_site_to_ligand_A"] <= 2.5]
    bridge_counts = bridging.groupby("system")["site_id"].count().rename("n_bridge_sites")

    df = joined.merge(bridge_counts, on="system", how="left")
    df["n_bridge_sites"] = df["n_bridge_sites"].fillna(0)
    df["mace_stable_water_score"] = df["restrained_occ0.7"]
    df["random_control"] = np.random.normal(0, 1, size=len(df))

    df.to_csv(args.out_csv, index=False)

    sub = df.dropna(subset=["mace_stable_water_score", "dry", "pkd"])
    r_dry, p_dry = spearmanr(sub["dry"], sub["pkd"])
    r_wet, p_wet = spearmanr(sub["mace_stable_water_score"], sub["pkd"])
    r_br, p_br = spearmanr(sub["n_bridge_sites"], sub["pkd"])

    fig, axes = plt.subplots(1, 3, figsize=(15, 5))

    # Panel A: Stable Hydration Sites distribution
    axes[0].hist(sites["occupancy"], bins=30, color="steelblue", edgecolor="black", alpha=0.7)
    axes[0].axvline(0.70, color="crimson", linestyle="--", label="Stable Threshold (0.70)")
    axes[0].set_xlabel("Hydration Site Occupancy")
    axes[0].set_ylabel("Number of Sites")
    axes[0].set_title(f"A: Site Occupancy Distribution (N={len(sites)})")
    axes[0].legend()

    # Panel B: Dry vs Stable Hydrated Score
    axes[1].scatter(sub["dry"], sub["pkd"], color="gray", alpha=0.5, label=f"Dry (rho={r_dry:.3f})")
    axes[1].scatter(sub["mace_stable_water_score"], sub["pkd"], color="teal", alpha=0.5, label=f"Stable Water (rho={r_wet:.3f})")
    axes[1].set_xlabel("Interaction Energy (kcal/mol)")
    axes[1].set_ylabel("Experimental pKD")
    axes[1].set_title(f"B: MACE Interaction Energy (N={len(sub)})")
    axes[1].legend()

    # Panel C: Bridging Water Sites vs pKD
    axes[2].scatter(sub["n_bridge_sites"], sub["pkd"], color="coral", alpha=0.6, edgecolors="k")
    axes[2].set_xlabel("Count of Bridging Hydration Sites (d <= 2.5 A)")
    axes[2].set_ylabel("Experimental pKD")
    axes[2].set_title(f"C: Bridging Water Association (rho={r_br:.3f})")

    plt.tight_layout()
    plt.savefig(args.figure, dpi=300)
    plt.close()

    report_text = f"""MACE-Predicted Stable Water Scoring Report
Evaluated across {len(df)} complexes ({len(sub)} carrying water scores).
1. Dry MACE vs pKD: rho = {r_dry:.3f} (p = {p_dry:.2e})
2. MACE Stable Water Score vs pKD: rho = {r_wet:.3f} (p = {p_wet:.2e})
3. Bridging Sites Count vs pKD: rho = {r_br:.3f} (p = {p_br:.2e})
"""
    args.report.write_text(report_text)
    print(report_text)


if __name__ == "__main__":
    main()
