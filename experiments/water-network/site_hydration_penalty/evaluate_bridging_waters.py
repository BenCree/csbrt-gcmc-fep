#!/usr/bin/env python
"""Site Hydration Penalty: Bridging water displacement and retention against experimental affinity."""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def main() -> None:
    src = Path("../miel_water_ab/data/a71_joined.csv")
    out_csv = Path("data/water_scores.csv")
    fig_path = Path("figures/bridging_vs_dry.png")
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fig_path.parent.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(src)
    
    # Keep valid rows for dry and restrained_occ0.7
    # Rename restrained_occ0.7 to bridging_score
    df["bridging_score"] = df["restrained_occ0.7"]
    df.to_csv(out_csv, index=False)

    sub = df.dropna(subset=["dry", "bridging_score", "pkd"])
    r_dry, p_dry = spearmanr(sub["dry"], sub["pkd"])
    r_bridge, p_bridge = spearmanr(sub["bridging_score"], sub["pkd"])

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))

    axes[0].scatter(sub["dry"], sub["pkd"], color="gray", alpha=0.6, edgecolors="none")
    axes[0].set_xlabel("Dry MACE E_int (kcal/mol)")
    axes[0].set_ylabel("Experimental pKD")
    axes[0].set_title(f"A: Dry Receptor (N={len(sub)}, rho={r_dry:.3f})")

    axes[1].scatter(sub["bridging_score"], sub["pkd"], color="teal", alpha=0.6, edgecolors="none")
    axes[1].set_xlabel("Bridging Hydration MACE E_int (kcal/mol)")
    axes[1].set_ylabel("Experimental pKD")
    axes[1].set_title(f"B: Bridging Water Model (N={len(sub)}, rho={r_bridge:.3f})")

    plt.tight_layout()
    plt.savefig(fig_path, dpi=300)
    plt.close()

    print(f"Site Hydration: N={len(sub)}, Dry rho={r_dry:.3f} (p={p_dry:.2e}), Bridging rho={r_bridge:.3f} (p={p_bridge:.2e})")


if __name__ == "__main__":
    main()
