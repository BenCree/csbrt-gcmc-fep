"""Evaluation script for mace_polar_charge_solvation_funnel.

Evaluates MACE-POLAR (formal charges) and MACE-OFF interaction energies
against experimental binding affinities across Mac1 complexes.
"""

import glob
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def main():
    polar_files = sorted(glob.glob("/home/ben/code/al_mace/results/wateint_mace_polar_formal/*.csv"))
    off_files = sorted(glob.glob("/home/ben/code/al_mace/results/wateint_mace_off_zero/*.csv"))

    if not polar_files or not off_files:
        raise FileNotFoundError("MACE interaction energy results files not found.")

    df_polar = pd.concat([pd.read_csv(f) for f in polar_files], ignore_index=True)
    df_off = pd.concat([pd.read_csv(f) for f in off_files], ignore_index=True)

    merged = pd.merge(df_polar, df_off, on="complex_name", suffixes=("_polar", "_off"))

    t493_path = "/home/ben/code/al_mace/datasets/claimcheck/size_confound/data/per_ligand_t493.csv"
    t493 = pd.read_csv(t493_path)
    joined = pd.merge(merged, t493[["complex_name", "butina_cluster"]], on="complex_name")

    sane = joined[
        joined["sane_wet_polar"]
        & joined["sane_wet_off"]
        & joined["sane_dry_polar"]
        & joined["sane_dry_off"]
    ].copy()

    rng = np.random.default_rng(20260929)
    sane["shuffled_pkd"] = rng.permutation(sane["experimental_pKD_polar"].values)

    out_df = pd.DataFrame({
        "complex_name": sane["complex_name"],
        "butina_cluster": sane["butina_cluster"].astype(int),
        "e_int_polar_dry": sane["e_int_dry_polar"].astype(float),
        "e_int_polar_wet": sane["e_int_wet_polar"].astype(float),
        "e_int_off_dry": sane["e_int_dry_off"].astype(float),
        "e_int_off_wet": sane["e_int_wet_off"].astype(float),
        "d_water_polar": sane["d_water_polar"].astype(float),
        "experimental_pkd": sane["experimental_pKD_polar"].astype(float),
        "shuffled_pkd": sane["shuffled_pkd"].astype(float),
    })

    os.makedirs("data", exist_ok=True)
    out_df.to_csv("data/mace_polar_water_scoring.csv", index=False)
    print(f"Wrote data/mace_polar_water_scoring.csv ({len(out_df)} rows, {out_df['butina_cluster'].nunique()} clusters)")

    os.makedirs("figures", exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(11, 10))

    # Panel A: Polar vs Off dry (K1)
    ax = axes[0, 0]
    ax.scatter(out_df["e_int_polar_dry"], out_df["e_int_off_dry"], alpha=0.5, c="#1f77b4", edgecolors="none")
    r_k1, _ = spearmanr(out_df["e_int_polar_dry"], out_df["e_int_off_dry"])
    ax.set_title(f"K1: Polar vs Off Dry Eint Parity (r = {r_k1:.3f})", fontsize=11)
    ax.set_xlabel("MACE-POLAR Dry Eint (kcal/mol)")
    ax.set_ylabel("MACE-OFF Dry Eint (kcal/mol)")
    ax.grid(True, linestyle="--", alpha=0.5)

    # Panel B: Polar dry vs shuffled (R1)
    ax = axes[0, 1]
    ax.scatter(out_df["e_int_polar_dry"], out_df["shuffled_pkd"], alpha=0.5, c="#7f7f7f", edgecolors="none")
    r_r1, _ = spearmanr(out_df["e_int_polar_dry"], out_df["shuffled_pkd"])
    ax.set_title(f"R1: Shuffled Control Null (r = {r_r1:.3f})", fontsize=11)
    ax.set_xlabel("MACE-POLAR Dry Eint (kcal/mol)")
    ax.set_ylabel("Shuffled Affinity pKD")
    ax.grid(True, linestyle="--", alpha=0.5)

    # Panel C: Polar dry vs pKD (H1)
    ax = axes[1, 0]
    ax.scatter(out_df["e_int_polar_dry"], out_df["experimental_pkd"], alpha=0.5, c="#2ca02c", edgecolors="none")
    r_h1, _ = spearmanr(out_df["e_int_polar_dry"], out_df["experimental_pkd"])
    ax.set_title(f"H1: MACE-POLAR Dry Eint vs pKD (r = {r_h1:.3f})", fontsize=11)
    ax.set_xlabel("MACE-POLAR Dry Eint (kcal/mol)")
    ax.set_ylabel("Experimental Affinity pKD")
    ax.grid(True, linestyle="--", alpha=0.5)

    # Panel D: Polar wet vs pKD (H2)
    ax = axes[1, 1]
    ax.scatter(out_df["e_int_polar_wet"], out_df["experimental_pkd"], alpha=0.5, c="#d62728", edgecolors="none")
    r_h2, _ = spearmanr(out_df["e_int_polar_wet"], out_df["experimental_pkd"])
    ax.set_title(f"H2: MACE-POLAR Wet Eint vs pKD (r = {r_h2:.3f})", fontsize=11)
    ax.set_xlabel("MACE-POLAR Wet Eint (kcal/mol)")
    ax.set_ylabel("Experimental Affinity pKD")
    ax.grid(True, linestyle="--", alpha=0.5)

    fig.suptitle(
        f"MACE-POLAR Formal Charge and Solvation Scoring (N={len(out_df)} complexes, {out_df['butina_cluster'].nunique()} Butina clusters)",
        fontsize=12,
        y=0.98,
    )
    fig.tight_layout()
    fig.savefig("figures/mace_polar_charge_solvation.png", dpi=300)
    print("Saved figures/mace_polar_charge_solvation.png")


if __name__ == "__main__":
    main()
