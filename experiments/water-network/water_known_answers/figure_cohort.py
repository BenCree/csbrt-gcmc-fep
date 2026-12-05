"""What the cohort looks like: the funnel, the one scatter it can draw, and why.

THREE PANELS, and the middle one is the scatter every experiment here aims at.

  left    The admission funnel. How many wild-type against point-mutant pairs
          sharing a ligand exist in the Protein Data Bank, and how many survive
          each criterion. The bar that collapses is the finding.
  middle  THE SCATTER. Measured ddG on x, computed water term on y, one point per
          condition. y = x is what a term that needed no calibration would look
          like; the dashed line is the factor fitted to SiaP alone. A calibration
          question needs points at several x values and this panel shows how many
          there are.
  right   The same water term plotted by structure pair, which is why the middle
          panel has no fitted line. The quantity moves by tens of kcal/mol under
          a protonation choice, and a factor fitted through that is a factor
          fitted through noise.

Points, never their mean. Dataset and size on the figure, beside the resampling
unit, because a figure travels away from its paragraph.
"""
from __future__ import annotations

import argparse
import csv
import statistics
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--funnel", required=True)
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--siap", required=True)
    ap.add_argument("--quarantine", required=True)
    ap.add_argument("--png", required=True)
    ap.add_argument("--report", required=True)
    a = ap.parse_args()

    lines: list[str] = []

    def say(s: str) -> None:
        print(s, flush=True)
        lines.append(s)

    funnel = list(csv.DictReader(open(a.funnel)))
    cohort = list(csv.DictReader(open(a.cohort)))
    snap = list(csv.DictReader(open(a.siap)))
    quar = list(csv.DictReader(open(a.quarantine)))

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.2))

    # ---- left: the funnel
    ax = axes[0]
    labels = [r["criterion"] for r in funnel]
    counts = [int(r["n_pairs_surviving"]) for r in funnel]
    ypos = list(range(len(labels)))[::-1]
    ax.barh(ypos, counts, color="#4878a8", height=0.62)
    ax.set_yticks(ypos)
    ax.set_yticklabels([lab if len(lab) < 46 else lab[:44] + ".." for lab in labels],
                       fontsize=8)
    ax.set_xscale("symlog")
    for y, c in zip(ypos, counts, strict=True):
        ax.text(max(c, 0.6) * 1.25, y, str(c), va="center", fontsize=9)
    ax.set_xlabel("wild-type against point-mutant pairs surviving")
    ax.set_title("A. the admission funnel", loc="left", fontsize=10)
    ax.set_xlim(left=0)

    # ---- middle: THE SCATTER
    ax = axes[1]
    by_lig: dict[str, list[float]] = {}
    measured: dict[str, float] = {}
    for r in snap:
        by_lig.setdefault(r["ligand"], []).append(float(r["ddg_water"]))
        if (r.get("measured") or "").strip():
            measured[r["ligand"]] = float(r["measured"])
    xs, ys = [], []
    for lig, m in measured.items():
        for v in by_lig[lig]:
            xs.append(m)
            ys.append(v)
    if xs:
        ax.scatter(xs, ys, s=64, color="#c0392b", zorder=3,
                   label=f"SiaP Neu5Ac, {len(xs)} conditions")
        k = statistics.mean(ys) / xs[0]
        lim = max(max(ys) * 1.15, 8)
        ax.plot([0, lim], [0, lim], color="#666666", lw=1.2,
                label="y = x, no calibration needed")
        ax.plot([0, lim / k], [0, lim], "--", color="#c0392b", lw=1.2,
                label=f"y = {k:.1f} x, fitted to this one pair")
        ax.set_xlim(0, max(8, xs[0] * 2))
        ax.set_ylim(0, lim)
    for r in cohort:
        if (r.get("water_term_kcal") or "").strip():
            ax.scatter([float(r["measured_ddg_kcal"])], [float(r["water_term_kcal"])],
                       s=64, marker="s", color="#2e7d32", zorder=4)
    ax.set_xlabel("measured $\\Delta\\Delta G$ (kcal/mol), ITC at 298 K")
    ax.set_ylabel("computed paired water term (kcal/mol)")
    ax.set_title("B. every known answer available", loc="left", fontsize=10)
    ax.legend(fontsize=8, loc="upper left", frameon=False)
    ax.text(0.98, 0.03, "one x value; a factor cannot be told\nfrom a system-specific "
            "one on one point", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=8, color="#555555")

    # ---- right: the instability
    ax = axes[2]
    order = sorted(by_lig)
    for i, lig in enumerate(order):
        vals = by_lig[lig]
        ax.scatter([i] * len(vals), vals, s=52,
                   color="#c0392b" if lig in measured else "#4878a8", zorder=3)
        ax.plot([i, i], [min(vals), max(vals)], color="#999999", lw=1, zorder=2)
    ax.axhline(0, color="#333333", lw=1)
    for lig, m in measured.items():
        ax.axhline(m, color="#2e7d32", lw=1.4, ls=":",
                   label=f"the measured answer, {m} kcal/mol")
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order)
    ax.set_xlabel("structure pair (ligand)")
    ax.set_ylabel("paired water term (kcal/mol)")
    ax.set_title("C. the same term, four conditions each", loc="left", fontsize=10)
    ax.legend(fontsize=8, frameon=False, loc="lower right")
    spread = max(v for vs in by_lig.values() for v in vs) - \
        min(v for vs in by_lig.values() for v in vs)
    ax.text(0.03, 0.03, f"range {spread:.1f} kcal/mol", transform=ax.transAxes,
            fontsize=8, color="#555555")

    n_sys = len({r["system"] for r in cohort})
    fig.suptitle(
        f"Known-answer pairs for a water term. Protein Data Bank census, "
        f"{counts[0]} measured WT/point-mutant pairs sharing a ligand, "
        f"{len(cohort)} admitted over {n_sys} independent system"
        f"{'' if n_sys == 1 else 's'}; {len(quar)} quarantined. "
        f"Resampling unit: system.", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(a.png, dpi=170)
    say(f"wrote {a.png}")
    say(f"funnel: {counts}")
    say(f"cohort {len(cohort)} pairs over {n_sys} systems, {len(quar)} quarantined")
    with open(a.report, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
