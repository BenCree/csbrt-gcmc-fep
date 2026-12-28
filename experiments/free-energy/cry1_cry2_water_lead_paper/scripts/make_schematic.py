#!/usr/bin/env python3
"""Draw clean LaTeX-typeset 5-step graphical abstract workflow schematic (F1) for cry1_cry2_water_lead_paper."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon, Wedge
import matplotlib.pyplot as plt
import numpy as np


PALETTE = {
    "gci": "#0072B2",
    "spo": "#009E73",
    "polar": "#CC79A7",
    "rbfe": "#D55E00",
    "lead": "#E69F00",
    "slate": "#334155",
    "ink": "#111827",
}


def _configure_latex() -> None:
    plt.rcParams.update({
        "text.usetex": True,
        "font.family": "serif",
        "font.serif": ["Computer Modern Roman"],
        "font.size": 8.0,
    })


def _draw_step_icon(ax, kind: str, cx: float, cy: float, color: str) -> None:
    """Draw a clean vector scientific icon inside the upper badge of each workflow card."""
    ax.add_patch(Circle((cx, cy), 0.36, facecolor="white", edgecolor=color, lw=1.1, zorder=3))

    if kind == "gci":
        ax.add_patch(Circle((cx, cy), 0.23, facecolor="none", edgecolor=color, lw=1.15, ls="-", zorder=4))
        ax.add_patch(Circle((cx - 0.08, cy + 0.05), 0.048, facecolor="#0072B2", zorder=5))
        ax.add_patch(Circle((cx + 0.07, cy - 0.05), 0.048, facecolor="#009E73", zorder=5))
        arr = FancyArrowPatch((cx - 0.14, cy - 0.10), (cx + 0.14, cy + 0.10),
                              arrowstyle="<->,head_length=3.2,head_width=2.0", lw=1.05, color=color, zorder=6)
        ax.add_patch(arr)
    elif kind == "spo":
        for gx in (-0.16, 0.0, 0.16):
            for gy in (-0.14, 0.02, 0.16):
                ax.add_patch(Circle((cx + gx, cy + gy), 0.017, facecolor="#94A3B8", zorder=4))
        ax.add_patch(Circle((cx, cy), 0.25, facecolor="none", edgecolor=color, lw=0.85, ls="--", zorder=4))
        ax.add_patch(Circle((cx - 0.05, cy - 0.02), 0.062, facecolor="#D55E00", edgecolor="white", lw=0.6, zorder=5))
        ax.add_patch(Circle((cx + 0.03, cy + 0.06), 0.038, facecolor="#CBD5E1", edgecolor="#475569", lw=0.5, zorder=5))
        ax.add_patch(Circle((cx + 0.04, cy - 0.09), 0.038, facecolor="#CBD5E1", edgecolor="#475569", lw=0.5, zorder=5))
        arr = FancyArrowPatch((cx - 0.15, cy - 0.02), (cx + 0.21, cy - 0.02),
                              arrowstyle="-|>,head_length=3.5,head_width=2.2", lw=1.15, color=color, zorder=6)
        ax.add_patch(arr)
    elif kind == "polar":
        p1 = (cx - 0.16, cy - 0.10)
        p2 = (cx + 0.16, cy - 0.10)
        pw = (cx, cy + 0.14)
        ax.plot([p1[0], pw[0], p2[0]], [p1[1], pw[1], p2[1]], ls=":", lw=1.2, color=color, zorder=4)
        ax.plot([p1[0], p2[0]], [p1[1], p2[1]], ls="--", lw=0.9, color="#64748B", zorder=4)
        ax.add_patch(Circle(p1, 0.060, facecolor="#0072B2", zorder=5))
        ax.add_patch(Circle(p2, 0.060, facecolor="#E69F00", zorder=5))
        ax.add_patch(Circle(pw, 0.065, facecolor="#D55E00", zorder=5))
    elif kind == "rbfe":
        ax.add_patch(FancyBboxPatch((cx - 0.18, cy - 0.14), 0.36, 0.28,
                                    boxstyle="round,pad=0.02,rounding_size=0.05",
                                    facecolor="none", edgecolor=color, lw=1.0, ls="--", zorder=4))
        ax.add_patch(Circle((cx - 0.10, cy + 0.04), 0.055, facecolor="#0072B2", zorder=5))
        ax.add_patch(Circle((cx + 0.10, cy - 0.04), 0.055, facecolor="#009E73", zorder=5))
        arr = FancyArrowPatch((cx - 0.14, cy - 0.12), (cx + 0.15, cy + 0.11),
                              arrowstyle="-|>,head_length=3.5,head_width=2.2", lw=1.2, color=color, zorder=6)
        ax.add_patch(arr)
    elif kind == "lead":
        arc = Wedge((cx, cy + 0.02), 0.24, 195, 345, width=0.05, facecolor="#64748B", alpha=0.65, zorder=4)
        ax.add_patch(arc)
        ang = np.linspace(0, 2 * np.pi, 7)[:-1]
        hx = cx + 0.11 * np.cos(ang)
        hy = cy + 0.04 + 0.11 * np.sin(ang)
        ax.add_patch(Polygon(np.column_stack([hx, hy]), closed=True, facecolor=color, alpha=0.35, edgecolor=color, lw=1.3, zorder=5))
        ax.add_patch(Circle((cx - 0.13, cy - 0.10), 0.042, facecolor="#0072B2", zorder=6))
        ax.add_patch(Circle((cx + 0.13, cy - 0.10), 0.042, facecolor="#0072B2", zorder=6))


def draw_workflow_schematic(out_png: Path, out_sidecar: Path) -> None:
    _configure_latex()
    w_in = 183.0 / 25.4
    h_in = 68.0 / 25.4
    fig, ax = plt.subplots(figsize=(w_in, h_in), dpi=300)
    ax.set_xlim(0.0, 12.6)
    ax.set_ylim(0.0, 4.68)
    ax.set_aspect("equal")
    ax.axis("off")

    steps = [
        (0.14, "#EEF5FB", PALETTE["gci"], "gci",
         "\\textbf{1. Active-Boundary}\n\\textbf{Coupled GCI}",
         "Adams-$B$ exchange,\nreflective pocket wall,\nGC-TI and MBAR"),
        (2.64, "#ECFDF5", PALETTE["spo"], "spo",
         "\\textbf{2. Screened 6D}\n\\textbf{SPO-GCMC}",
         "Dynamic cavity voxels,\noctahedral dipole cones,\nHastings balance"),
        (5.14, "#FDF2F8", PALETTE["polar"], "polar",
         "\\textbf{3. Crystal Waters}\n\\textbf{\\& Polarizable NNPs}",
         "Holo site recovery,\nMACE-POLAR-1M and\nUMA 3-body checks"),
        (7.64, "#FFF4ED", PALETTE["rbfe"], "rbfe",
         "\\textbf{4. Multi-Target}\n\\textbf{Water-Seeded RBFE}",
         "Water-Set, EV-A71\nforensics, Hsp90 regimes,\nand OpenFE TI/MBAR"),
        (10.14, "#FEFCE8", PALETTE["lead"], "lead",
         "\\textbf{5. Prospective CRY1}\n\\textbf{\\& CRY2 Discovery}",
         "Deposited PDB networks,\nTrp lid, ITbM cutouts,\nProLIF and explicit MD"),
    ]

    bw = 2.16
    bh = 4.18
    y0 = 0.25

    for idx, (x0, fc, ec, icon_kind, hdr, body) in enumerate(steps):
        patch = FancyBboxPatch(
            (x0, y0),
            bw,
            bh,
            boxstyle="round,pad=0.04,rounding_size=0.14",
            facecolor=fc,
            edgecolor=ec,
            linewidth=1.15,
            zorder=1,
        )
        ax.add_patch(patch)
        cx = x0 + bw / 2.0
        _draw_step_icon(ax, icon_kind, cx, y0 + bh - 0.80, ec)
        ax.text(cx, y0 + 2.26, hdr, ha="center", va="center", fontsize=5.8, linespacing=1.18, color=PALETTE["ink"], zorder=4)
        ax.text(cx, y0 + 1.06, body, ha="center", va="center", fontsize=5.0, color=PALETTE["slate"], linespacing=1.30, zorder=4)

        if idx < len(steps) - 1:
            ax_start = x0 + bw + 0.06
            ax_end = steps[idx + 1][0] - 0.06
            arr = FancyArrowPatch(
                (ax_start, y0 + bh / 2.0),
                (ax_end, y0 + bh / 2.0),
                arrowstyle="-|>,head_length=4.0,head_width=2.5",
                lw=1.2,
                color="#475569",
                zorder=5,
            )
            ax.add_patch(arr)

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.subplots_adjust(left=0.005, right=0.995, top=0.985, bottom=0.015)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)

    out_sidecar.parent.mkdir(parents=True, exist_ok=True)
    out_sidecar.write_text(
        "# Figure 1 Commentary: Three-Act Pocket Hydration, Benchmark Validation, and CRY1/CRY2 Discovery Workflow\n\n"
        "- **Lead finding**: Five sequential open-source stages link grand-canonical method physics and multi-target validation benchmarks to prospective CRY1 and CRY2 screening.\n"
        "- **Stage 1 (Act I, Method 1)**: Combines coupled chemical-potential replica exchange, reflective active titration boundaries, bulk TIP3P engine calibration, and dual GC-TI and 1D MBAR estimators.\n"
        "- **Stage 2 (Act I, Method 2)**: Accelerates crowded insertions via dynamically screened 1.25 A cavity voxels, 24-rotation octahedral dipole cones, and exact Hastings balance to close wet-minus-dry hysteresis.\n"
        "- **Stage 3 (Act II, Benchmark 1)**: Evaluates holo crystal-water recovery across PLA15, Hsp90 3RLP, EV-A71 2A, and 14 benchmark crystals alongside polarizable MACE-POLAR-1M and UMA interaction decompositions.\n"
        "- **Stage 4 (Act II, Benchmarks 2 and 3)**: Audits multi-target Water-Set errors, EV-A71 2A replicate-scatter forensics and distinct-frame recovery, and Hsp90 3RLP four-regime displacement and 22-window OpenFE TI/MBAR completion.\n"
        "- **Stage 5 (Act III, Prospective CRY1 and CRY2)**: Applies the validated workflow to 18 deposited cryptochrome PDB crystals, Trp399/Trp417 rotamer switches, 34,447 docked Nagoya ITbM compounds, quantum dual-lead cutouts, and explicit-water trajectories.\n"
        "- **Visual key and error bars**: Rounded cards and arrows show conceptual workflow stages only without empirical outcome numbers or error bars.\n"
        "- **Data sources**: `/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt/cavity_dipole_loch.py`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/csbrt/src/csbrt/spo_screened_voxel.py`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/permeable_vs_restrained_water_network/results/claims.json`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/water-network/gcmc_placement_holo/results/claims.json`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/hsp90_3rlp_openfe_22win_spo_ti_completion/results/claims.json`, "
        "`/home/ben/code/projects/free-energy/csbrt-gcmc-fep/experiments/free-energy/cry1_cry2_pdb_only_water_and_prolif_leads/results/claims.json`.\n",
        encoding="utf-8",
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-png", type=Path, required=True)
    ap.add_argument("--out-sidecar", type=Path, required=True)
    args = ap.parse_args(argv)
    draw_workflow_schematic(args.out_png, args.out_sidecar)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
