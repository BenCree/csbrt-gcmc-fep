#!/usr/bin/env python3
"""Draw Stage-1 zero-prose-on-canvas Nature crystal-water distribution figure and companion
3D pocket structure-and-water figure for P58 (ACT23) gcmc_placement_holo.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


EXP_DIR = Path(__file__).resolve().parents[1]
BLUE = "#0072B2"
VERMILION = "#D55E00"
GREY_PROT = "#9AA0A6"
DARK_LIG = "#1F2933"


def _apply_nature_rc() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7,
        "axes.labelsize": 7,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "legend.fontsize": 6.5,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.8,
        "ytick.major.size": 2.8,
    })


def draw_stage1_crystal_water_bars(rows: list[dict[str, str]], out_png: Path, out_md: Path) -> None:
    """Zero-prose-on-canvas paired bar chart of unfiltered vs filtered 8.0 A crystal waters across 15 receptors."""
    _apply_nature_rc()
    fig, ax = plt.subplots(1, 1, figsize=(183.0 / 25.4, 82.0 / 25.4), dpi=300)

    codes = [r["receptor"] for r in rows]
    unfilt = [int(r["n_crystal_unfiltered_8A"]) for r in rows]
    filt = [int(r["n_crystal_filtered_8A"]) for r in rows]
    x = np.arange(len(codes), dtype=np.float64)
    w = 0.36

    ax.bar(x - w / 2.0, unfilt, width=w, color=BLUE, label="Unfiltered within 8.0 A")
    ax.bar(x + w / 2.0, filt, width=w, color=VERMILION, label="Filtered (B < 40 A^2, occ >= 0.50)")
    ax.set_xticks(x)
    ax.set_xticklabels(codes, rotation=30, ha="right")
    ax.set_xlabel("PLA15 holo crystal receptor (PDB entry)")
    ax.set_ylabel("Crystallographic waters within 8.0 A (waters)")
    ax.set_ylim(0, max(max(unfilt) + 1.5, 11.5))
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out")
    ax.minorticks_off()
    ax.grid(False)
    ax.legend(frameon=False, loc="upper right")

    fig.tight_layout(pad=0.5)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)

    n_with_filt = sum(1 for v in filt if v > 0)
    tot_unfilt = sum(unfilt)
    tot_filt = sum(filt)
    out_md.write_text(
        "# Stage-1 PLA15 Holo Crystallographic Pocket Water Reference\n\n"
        f"**Twelve of 15 PLA15 holo crystal pockets retain ordered crystallographic waters (`{tot_filt}` of `{tot_unfilt}` waters within `8.0 A`).**\n\n"
        "- System: Authentic RCSB holo crystal structures for the `15` `PLA15` protein-ligand complexes (`1.67` to `2.42 A` resolution).\n"
        f"- Cohort size: `15` receptors (`{n_with_filt}` hold `>= 1` filtered water; `{15 - n_with_filt}` hold `0` filtered waters and enter `data/f1_excluded.csv` after simulation).\n"
        "- One bar pair: One `PLA15` receptor centered on its bound crystal ligand heavy-atom centroid (`R = 8.0 A`).\n"
        f"- Marks and colors: Blue bars (`{BLUE}`) count all deduplicated crystal water oxygens within `8.0 A` (`{tot_unfilt}` waters). Vermilion bars (`{VERMILION}`) count waters passing resolution `<= 2.5 A`, occupancy `>= 0.50`, and `B < 40.0 A^2` (`{tot_filt}` waters).\n"
        "- Error bars: None. Bars report exact water counts in each deposited RCSB entry.\n",
        encoding="utf-8",
    )


def draw_companion_stage1_pockets_3d(crystal_refs_dir: Path, codes: list[str], out_png: Path, out_md: Path) -> None:
    """Companion 3D principal-plane pocket side-chain, ligand-bond, and crystal-water projection across all 15 receptors."""
    _apply_nature_rc()
    fig, axes = plt.subplots(3, 5, figsize=(183.0 / 25.4, 144.0 / 25.4), dpi=300)

    for idx, (ax, code) in enumerate(zip(axes.flat, codes)):
        doc: dict[str, Any] = json.loads((crystal_refs_dir / f"{code}_crystal_ref.json").read_text(encoding="utf-8"))
        centre = np.asarray(doc["ligand_heavy_centroid_A"], dtype=np.float64)
        lig_xyz = np.asarray(doc["ligand_heavy_xyz_A"], dtype=np.float64).reshape(-1, 3)
        unfilt_w = doc["unfiltered_waters_8A"]
        filt_keys = {(w["chain"], w["resseq"], w["icode"]) for w in doc["filtered_waters_8A"]}

        kept_pts = np.asarray(
            [w["xyz_A"] for w in unfilt_w if (w["chain"], w["resseq"], w["icode"]) in filt_keys],
            dtype=np.float64,
        ).reshape(-1, 3)
        drop_pts = np.asarray(
            [w["xyz_A"] for w in unfilt_w if (w["chain"], w["resseq"], w["icode"]) not in filt_keys],
            dtype=np.float64,
        ).reshape(-1, 3)

        basis_src = np.vstack([p for p in (lig_xyz, kept_pts, drop_pts) if len(p) > 0]) - centre[None, :]
        if len(basis_src) >= 3:
            _, _, vt = np.linalg.svd(basis_src - basis_src.mean(axis=0), full_matrices=False)
            proj_mat = vt[:2].T
        else:
            proj_mat = np.eye(3, 2, dtype=np.float64)

        def _proj(pts: np.ndarray) -> np.ndarray:
            arr = np.asarray(pts, dtype=np.float64).reshape(-1, 3)
            if len(arr) == 0:
                return np.zeros((0, 2), dtype=np.float64)
            return (arr - centre[None, :]) @ proj_mat

        # Pocket side-chain heavy atoms within 6.0 A
        prot_pts_list = [
            xyz
            for r in doc.get("pocket_residues_6A", [])
            for xyz in r.get("atoms", {}).values()
        ]
        if prot_pts_list:
            pq = _proj(np.asarray(prot_pts_list, dtype=np.float64))
            ax.scatter(pq[:, 0], pq[:, 1], s=4.0, color=GREY_PROT, alpha=0.45, linewidths=0, zorder=1, label="Pocket side-chain heavy atom" if idx == 0 else None)

        # Bound crystal ligand heavy-atom bonds and atoms
        lq = _proj(lig_xyz)
        for bi, bj in doc.get("ligand_heavy_bonds", []):
            ax.plot([lq[bi, 0], lq[bj, 0]], [lq[bi, 1], lq[bj, 1]], color=DARK_LIG, lw=0.75, zorder=2)
        ax.scatter(lq[:, 0], lq[:, 1], s=7.0, color=DARK_LIG, linewidths=0, zorder=3, label="Bound ligand heavy atom" if idx == 0 else None)

        if len(drop_pts) > 0:
            dq = _proj(drop_pts)
            ax.scatter(dq[:, 0], dq[:, 1], s=22.0, facecolors="none", edgecolors=BLUE, linewidths=0.75, zorder=4, label="Excluded crystal water (B >= 40 A^2 or occ < 0.5)" if idx == 0 else None)
        if len(kept_pts) > 0:
            kq = _proj(kept_pts)
            ax.scatter(kq[:, 0], kq[:, 1], s=22.0, color=VERMILION, linewidths=0, zorder=5, label="Retained crystal water (B < 40 A^2, occ >= 0.5)" if idx == 0 else None)

        ax.set_xlim(-8.8, 8.8)
        ax.set_ylim(-8.8, 8.8)
        ax.set_aspect("equal")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.minorticks_off()
        ax.grid(False)
        ax.set_xticks([-6, 0, 6])
        ax.set_yticks([-6, 0, 6])
        if idx // 5 < 2:
            ax.set_xticklabels([])
            ax.set_xlabel(code, fontsize=6, labelpad=1.5)
        else:
            ax.set_xlabel(f"{code} x (A)", fontsize=6, labelpad=1.5)
        if idx % 5 != 0:
            ax.set_yticklabels([])
        else:
            ax.set_ylabel(f"{code} y (A)", fontsize=6, labelpad=1.5)

    handles, labels = [], []
    for ax in axes.flat:
        h, l = ax.get_legend_handles_labels()
        for hi, li in zip(h, l):
            if li not in labels:
                handles.append(hi)
                labels.append(li)
    if handles:
        fig.legend(handles, labels, frameon=False, loc="upper center", ncol=2, fontsize=6)
    fig.subplots_adjust(left=0.065, right=0.99, bottom=0.07, top=0.90, wspace=0.16, hspace=0.34)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)

    out_md.write_text(
        "# Companion 3D Pocket Side-Chain, Bound-Ligand, and Crystal-Water Views (`15` `PLA15` Pockets)\n\n"
        "**Principal-plane 3D pocket projections show retained and high-B-factor crystal waters around all 15 bound PLA15 ligands.**\n\n"
        "- System: All `15` `PLA15` holo binding pockets (`10GS` through `4GID`) projected onto each pocket's two principal 3D inertia axes.\n"
        "- Cohort size: `15` panels (`1` panel per receptor in `PLA15`, centered on the bound crystal ligand heavy-atom centroid).\n"
        f"- Marks and colors: Grey dots (`{GREY_PROT}`) mark pocket heavy atoms within `6.0 A`. Charcoal segments (`{DARK_LIG}`) mark bound ligand heavy-atom bonds. Filled vermilion circles (`{VERMILION}`) mark retained crystal waters (`B < 40.0 A^2`, occupancy `>= 0.50`). Open blue circles (`{BLUE}`) mark excluded in-sphere crystal waters (`B >= 40.0 A^2` or occupancy `< 0.50`).\n"
        "- Error bars: None. Coordinates come directly from each deposited RCSB crystal entry.\n",
        encoding="utf-8",
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--exp-dir", type=Path, default=EXP_DIR)
    args = ap.parse_args(argv)

    exp_dir = args.exp_dir.resolve()
    rows = list(csv.DictReader((exp_dir / "data" / "staged_receptors_15.csv").open(newline="", encoding="utf-8")))
    draw_stage1_crystal_water_bars(
        rows,
        exp_dir / "figures" / "stage1_pla15_holo_crystal_waters.png",
        exp_dir / "figures" / "stage1_pla15_holo_crystal_waters.commentary.md",
    )
    draw_companion_stage1_pockets_3d(
        exp_dir / "data" / "crystal_refs",
        [r["receptor"] for r in rows],
        exp_dir / "figures" / "companion_stage1_pla15_holo_pockets_3d.png",
        exp_dir / "figures" / "companion_stage1_pla15_holo_pockets_3d.commentary.md",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
