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
    ax.add_patch(Circle((cx, cy), 0.36, facecolor="white", edgecolor=color, lw=1.1, zorder=3))

    if kind == "prep":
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
        ax.add_patch(Circle((cx + 0.10, cy - 0.04), 0.055, facecolor="#0072B2", zorder=5))
        arr = FancyArrowPatch((cx - 0.14, cy - 0.12), (cx + 0.15, cy + 0.11),
                              arrowstyle="-|>,head_length=3.5,head_width=2.2", lw=1.2, color=color, zorder=6)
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
        (0.14, "#EEF5FB", PALETTE["cry1"], "prep",
         "\\textbf{1. Predict Pocket}\n\\textbf{Water Sites}",
         "Hsp90 \\& EV-A71 F1,\n100 K B-factors, and\nPDB crystal mapping"),
        (2.64, "#FDF2F8", PALETTE["polar"], "polar",
         "\\textbf{2. Polarizable}\n\\textbf{Strength \\& 3-Body}",
         "MACE-POLAR-1M\nand UMA anchor \\&\nbridging energetics"),
        (5.14, "#FFF4ED", PALETTE["cry2"], "rbfe",
         "\\textbf{3. Rescue RBFE}\n\\textbf{Accuracy}",
         "Pre-perturbation\nGCMC on water-set,\nEV-A71, and Hsp90"),
        (7.64, "#ECFDF5", PALETTE["spo"], "spo",
         "\\textbf{4. Non-Permeable}\n\\textbf{GCI \\& SPO-GCMC}",
         "Sealed active wall\nand 6D screened\nhysteresis closure"),
        (10.14, "#FEFCE8", PALETTE["lead"], "lead",
         "\\textbf{5. Prospective CRY}\n\\textbf{Direct Selection}",
         "ITbM GCI, ProLIF,\nlabile overlap, crystal\ncomparison \\& MD"),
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
        _draw_step_icon(ax, icon_kind, cx, y0 + bh - 0.72, ec)
        ax.text(cx, y0 + 2.24, hdr, ha="center", va="center", fontsize=6.4, linespacing=1.18, color=PALETTE["ink"], zorder=4)
        ax.text(cx, y0 + 0.96, body, ha="center", va="center", fontsize=5.8, color=PALETTE["slate"], linespacing=1.28, zorder=4)

        if idx < len(steps) - 1:
            ax_start = x0 + bw + 0.05
            ax_end = steps[idx + 1][0] - 0.05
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
        "# Figure 1 Commentary: Five-Stage Open-Source Hydration and Direct-Observation Lead Workflow\n\n"
        "- **System and scope**: Conceptual overview of the five-stage open-source workflow from general protein benchmarks "
        "to prospective mammalian CRY1 and CRY2 screening of the 34,447-compound Nagoya University ITbM library: "
        "(1) pocket water-site prediction (`F1`) and crystallographic thermal-order checks, (2) polarizable `MACE-POLAR-1M` "
        "anchor and three-body bridging energetics (with `UMA` cross-potential parity in Supplementary Information), "
        "(3) pre-perturbation GCMC seeding for dewetting RBFE accuracy (`water-set`, `EV-A71 2A`, `Hsp90 3RLP`), "
        "(4) active-boundary GCI water-network stability and dynamically screened `6D` SPO-GCMC hysteresis closure, and "
        "(5) direct physical-observation selection across GCI stabilization, `ProLIF` contact similarity, apo-labile water "
        "replacement, dual-isoform minimax Pareto ranking, and explicit-water MD stability.\n"
        "- **Visual key and error bars**: Vector icons and directed arrows depict sequential workflow stages; no empirical "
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
