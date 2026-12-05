#!/usr/bin/env python
"""make_schematic: a conceptual diagram of the EV-A71 2A GCMC-FEP audit and test pipeline (PUB-VIS-6, item a).
Boxes and arrows with short labels; no numbers or results are drawn. Pending stages are drawn dashed.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

DONE = ["GCMC\ndensity", "bound\nseed", "FEP\nedges", "scatter\naudit", "edge\nfilter", "spread\nfit", "GCMC\nA/B", "GCI\npilot", "seeded\nrerun", "standard\naccuracy", "csbrt\nv1.0", "water\natlas", "OpenFE\nslice", "GCI\nREX", "GCI\ncalib", "site\nconsistency"]
TODO = ["3RLP\n3-mode", "unseeded\nbaseline"]
NAVY = "#111987"
GREY = "#8a8a8a"


def position(i: int, rows: int) -> tuple[float, float]:
    per_row = -(-(len(DONE) + len(TODO)) // rows)
    r, c = divmod(i, per_row)
    return c * 1.0, -r * 1.2


def draw(out_png: Path, rows: int = 2) -> None:
    mm = 1 / 25.4
    names = DONE + TODO
    per_row = -(-len(names) // rows)
    width_mm, height_mm = (183, 62) if rows == 2 else (183, 38)
    fig, ax = plt.subplots(figsize=(width_mm * mm, height_mm * mm), dpi=300)
    ax.set_xlim(-0.3, per_row + 0.1)
    ax.set_ylim(-1.2 * (rows - 1) - 0.7, 0.9)
    ax.axis("off")
    plt.rcParams["font.family"] = "DejaVu Sans"
    size = 6.5 if rows == 2 else 5.5
    for i, name in enumerate(names):
        todo = name in TODO
        x, y = position(i, rows)
        col = GREY if todo else NAVY
        ax.add_patch(
            FancyBboxPatch(
                (x, y - 0.32), 0.82, 0.64,
                boxstyle="round,pad=0.02", lw=0.8, ec=col, fc="white",
                ls="--" if todo else "-",
            )
        )
        ax.text(x + 0.41, y, name, ha="center", va="center", fontsize=size, color=col)
        nxt = i + 1
        if nxt < len(names) and position(nxt, rows)[1] == y:
            ax.add_patch(FancyArrowPatch((x + 0.84, y), (x + 1.0, y), arrowstyle="-|>", mutation_scale=6, lw=0.6, color=col))
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-png", required=True)
    ap.add_argument("--rows", type=int, default=2)
    a = ap.parse_args(argv)
    draw(Path(a.out_png), a.rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
