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


# Cohesive Okabe-Ito / Nature journal palette used across all main and SI figures
PALETTE = {
    "cry1": "#0072B2",
    "cry2": "#D55E00",
    "spo": "#009E73",
    "polar": "#CC79A7",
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
    # Soft circular icon backdrop
    ax.add_patch(Circle((cx, cy), 0.36, facecolor="white", edgecolor=color, lw=1.1, zorder=3))

    if kind == "prep":
        # Protein pocket arc + protonated His ring
        arc = Wedge((cx - 0.04, cy), 0.24, 110, 290, width=0.06, facecolor=color, alpha=0.85, zorder=4)
        ax.add_patch(arc)
        pts = np.array([
            [cx + 0.04, cy + 0.13],
            [cx + 0.17, cy + 0.06],
            [cx + 0.14, cy - 0.10],
            [cx - 0.01, cy - 0.10],
            [cx - 0.04, cy + 0.06],
        ])
        ax.add_patch(Polygon(pts, closed=True, facecolor="none", edgecolor=color, lw=1.15, zorder=4))
        ax.add_patch(Circle((cx + 0.17, cy + 0.06), 0.032, facecolor=color, zorder=5))
    elif kind == "spo":
        # Voxel grid + water molecule oriented along dipole arrow
        for gx in (-0.16, 0.0, 0.16):
            for gy in (-0.14, 0.02, 0.16):
                ax.add_patch(Circle((cx + gx, cy + gy), 0.018, facecolor="#94A3B8", zorder=4))
        ax.add_patch(Circle((cx - 0.04, cy - 0.02), 0.065, facecolor="#D55E00", edgecolor="white", lw=0.6, zorder=5))
        ax.add_patch(Circle((cx + 0.04, cy + 0.06), 0.040, facecolor="#CBD5E1", edgecolor="#475569", lw=0.5, zorder=5))
        ax.add_patch(Circle((cx + 0.05, cy - 0.09), 0.040, facecolor="#CBD5E1", edgecolor="#475569", lw=0.5, zorder=5))
        arr = FancyArrowPatch((cx - 0.14, cy - 0.02), (cx + 0.22, cy - 0.02),
                              arrowstyle="-|>,head_length=3.5,head_width=2.2", lw=1.15, color=color, zorder=6)
        ax.add_patch(arr)
    elif kind == "gci":
        # Spherical boundary + smooth sigmoid titration curve
        ax.add_patch(Circle((cx, cy), 0.23, facecolor="none", edgecolor=color, lw=0.9, ls="--", zorder=4))
        xs = np.linspace(-0.18, 0.18, 40)
        ys = -0.13 + 0.26 / (1.0 + np.exp(-16.0 * xs))
        ax.plot(cx + xs, cy + ys, color=color, lw=1.5, zorder=5)
        ax.add_patch(Circle((cx + 0.06, cy + 0.07), 0.042, facecolor=color, zorder=6))
    elif kind == "polar":
        # Protein-Water-Ligand cooperative 3-body triangle
        p1 = (cx - 0.16, cy - 0.10)
        p2 = (cx + 0.16, cy - 0.10)
        pw = (cx, cy + 0.14)
        ax.plot([p1[0], pw[0], p2[0]], [p1[1], pw[1], p2[1]], ls=":", lw=1.2, color=color, zorder=4)
        ax.plot([p1[0], p2[0]], [p1[1], p2[1]], ls="--", lw=0.9, color="#64748B", zorder=4)
        ax.add_patch(Circle(p1, 0.060, facecolor="#0072B2", zorder=5))
        ax.add_patch(Circle(p2, 0.060, facecolor="#E69F00", zorder=5))
        ax.add_patch(Circle(pw, 0.065, facecolor="#D55E00", zorder=5))
    elif kind == "lead":
        # Pocket contour + compact hexagon ligand + anchor water spheres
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
    h_in = 66.0 / 25.4
    fig, ax = plt.subplots(figsize=(w_in, h_in), dpi=300)
    ax.set_xlim(0.0, 12.2)
    ax.set_ylim(0.15, 3.35)
    ax.axis("off")

    steps = [
        (0.18, "#EEF5FB", PALETTE["cry1"], "prep",
         "\\textbf{1. Pocket}\n\\textbf{Preparation}",
         "Protonate receptor\nand ligand at pH 7.0;\ncap loop breaks"),
        (2.58, "#ECFDF5", PALETTE["spo"], "spo",
         "\\textbf{2. SPO-GCMC}\n\\textbf{Sampling}",
         "Steer water insertions\ninto cavity voids along\nlocal electric dipoles"),
        (4.98, "#FFF4ED", PALETTE["cry2"], "gci",
         "\\textbf{3. Network}\n\\textbf{Stability (GCI)}",
         "Titrate water chemical\npotential inside active\nsphere boundaries"),
        (7.38, "#FDF2F8", PALETTE["polar"], "polar",
         "\\textbf{4. Polarizable}\n\\textbf{Scoring}",
         "Evaluate three-body\nwater bridging with\nMACE-POLAR and UMA"),
        (9.78, "#FEFCE8", PALETTE["lead"], "lead",
         "\\textbf{5. Lead}\n\\textbf{Selection}",
         "Filter poses, packing,\nand dynamics; inspect\nleads for assay"),
    ]

    bw = 2.18
    bh = 2.82
    y0 = 0.32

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
        _draw_step_icon(ax, icon_kind, cx, y0 + bh - 0.58, ec)
        ax.text(cx, y0 + 1.48, hdr, ha="center", va="center", fontsize=7.2, linespacing=1.18, color=PALETTE["ink"], zorder=4)
        ax.text(cx, y0 + 0.66, body, ha="center", va="center", fontsize=6.3, color=PALETTE["slate"], linespacing=1.28, zorder=4)

        if idx < len(steps) - 1:
            ax_start = x0 + bw + 0.04
            ax_end = steps[idx + 1][0] - 0.04
            arr = FancyArrowPatch(
                (ax_start, y0 + bh / 2.0),
                (ax_end, y0 + bh / 2.0),
                arrowstyle="-|>,head_length=4.2,head_width=2.6",
                lw=1.15,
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
        "# Figure 1 Graphical Abstract: Five-Step Grand-Canonical Hydration and Isoform-Selective Lead-Discovery Workflow\n\n"
        "- **System and scope**: Conceptual overview of the five-stage open-source hydration and virtual-screening workflow "
        "applied prospectively to mammalian CRY1 and CRY2 FAD pockets: (1) physiological pH 7.0 receptor and ligand preparation, "
        "(2) Spatial-Polar Orientational (SPO) GCMC water sampling, (3) coupled Grand Canonical Integration (GCI) network "
        "stability titration inside active-boundary spheres, (4) polarizable neural-potential (MACE-POLAR-1M and UMA) "
        "three-body water-bridging evaluation, and (5) PoseBusters, pocket-packing, dynamic GCMC+MD, and visual lead selection.\n"
        "- **Visual key and error bars**: Vector icons and directed arrows represent sequential workflow stages; no empirical "
        "data points or error bars are plotted.\n",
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
