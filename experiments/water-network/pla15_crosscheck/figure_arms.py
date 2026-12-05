"""What the PLA15 scatter cannot show: the intervals, and whether the error is an offset.

THREE PANELS, EACH ANSWERING SOMETHING THE EXISTING SCATTER LEAVES OPEN.

  a  Ranking with its interval. The arms table already carries a bootstrap
     interval per arm and the scatter shows none, so a reader compares
     rho = 0.96 with rho = 0.89 as if the difference were resolved. At n = 15
     it is not: the intervals overlap heavily and the random control's own
     interval reaches +0.69. Drawing them is the difference between reporting
     a ranking and reporting a ranking that could not be told from noise.

  b  Bias against RMSE. MACE-OFF23 reaches rho = 0.84 with an RMSE of 72
     kcal/mol and a bias of +58.7. Those two numbers together say the ranking
     is largely intact and the magnitude is not, which is a different failure
     from a method that ranks badly, and neither the scatter nor a single
     accuracy number separates them.

  c  Residual against the reference, which says WHICH kind of offset. A flat
     band means a constant reference-state error, the sort a different
     definition of the separated state would remove. A sloped band means the
     error grows with the interaction energy, so it is not an offset at all
     and cannot be subtracted away. The fitted slope is printed per arm, with
     the fit run only where four or more systems carry a value.

EVERY NUMBER IS READ FROM `data/arms.csv` AND `data/scored.csv`. Nothing is
recomputed here, so this figure cannot disagree with the table it is drawn
from. n = 15 is on the figure because it is what sets every interval's width.
"""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

STYLE = {
    "orb_energy_kcal_mol":  ("#7B4FA8", "o", "miel Orb, fake-neutral"),
    "mace_asis_kcal_mol":   ("#B4472C", "s", "MACE-OFF23, as supplied"),
    "mace_cut6_kcal_mol":   ("#D9975A", "^", "MACE-OFF23, our 6 A cut"),
    "uma_charged_kcal_mol": ("#2F6F4E", "D", "UMA, real charges"),
    "uma_neutral_kcal_mol": ("#7FB8A4", "v", "UMA, forced neutral"),
}
GREY = "#666666"


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scored", required=True)
    parser.add_argument("--arms", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()

    matplotlib.rcParams.update({
        "figure.dpi": 200, "savefig.dpi": 400, "savefig.bbox": "tight",
        "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
        "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False,
        "axes.titlelocation": "left", "axes.titlepad": 13,
    })

    rows = list(csv.DictReader(open(args.scored, newline="")))
    arms = list(csv.DictReader(open(args.arms, newline="")))
    reference = np.array([number(r["reference_energy_kcal_mol"]) for r in rows])
    lines = []

    figure, (ax, bx, cx) = plt.subplots(1, 3, figsize=(12.6, 4.3))

    # ---- a. ranking, with the interval the table already carries -----------
    ranked = [r for r in arms if r["arm"] in STYLE or r["arm"] == "random_control"]
    ranked = sorted(ranked, key=lambda r: number(r["spearman"]))
    y = np.arange(len(ranked))
    for index, row in enumerate(ranked):
        colour, _, label = STYLE.get(row["arm"], (GREY, "o", "random control"))
        rho, lo, hi = (number(row["spearman"]), number(row["ci_lo"]),
                       number(row["ci_hi"]))
        ax.plot([lo, hi], [index, index], lw=1.3, color=colour,
                solid_capstyle="round")
        ax.plot([rho], [index], "o", ms=5.5, color=colour,
                markeredgecolor="white", markeredgewidth=0.8, zorder=3)
        lines.append(f"{label:28s} rho {rho:+.3f} [{lo:+.3f}, {hi:+.3f}]")
    ax.axvline(0, color="black", lw=0.7, ls=(0, (4, 3)))
    ax.set_yticks(y)
    ax.set_yticklabels([STYLE.get(r["arm"], (GREY, "o", "random control"))[2]
                        for r in ranked], fontsize=6.8)
    ax.set_xlabel("Spearman rho against the QM reference")
    ax.set_xlim(-0.65, 1.05)
    ax.set_title("$\\bf{a}$  Ranking, with its interval", loc="left")
    ax.text(0.0, 1.008, "95% bootstrap over the 15 systems. Every interval "
            "reaches the one below it.", transform=ax.transAxes, fontsize=6.2,
            color=GREY, va="bottom")

    # ---- b. bias against RMSE ----------------------------------------------
    for row in arms:
        if row["arm"] not in STYLE:
            continue
        colour, marker, label = STYLE[row["arm"]]
        rmse, bias = number(row["rmse_kcal"]), number(row["bias_kcal"])
        if not np.isfinite(rmse):
            continue
        bx.plot([bias], [rmse], marker, ms=9, color=colour,
                markeredgecolor="black", markeredgewidth=0.5)
        # The two MACE arms sit within 1.3 kcal/mol of each other on both axes,
        # so a single offset stacks their labels on top of one another.
        dy = {"mace_asis_kcal_mol": 9, "mace_cut6_kcal_mol": -14}.get(row["arm"], -14)
        bx.annotate(label, (bias, rmse), textcoords="offset points",
                    xytext=(0, dy), ha="center", fontsize=5.6, color=GREY)
        lines.append(f"{label:28s} RMSE {rmse:6.2f}  bias {bias:+7.2f} kcal/mol")
    bx.axvline(0, color="black", lw=0.7, ls=(0, (4, 3)))
    bx.set_xlabel("bias, predicted minus reference (kcal mol$^{-1}$)")
    bx.set_ylabel("RMSE (kcal mol$^{-1}$)")
    bx.set_title("$\\bf{b}$  Accuracy, split into offset and spread", loc="left")
    bx.text(0.0, 1.008, "far from zero on x and high on y: the magnitude is "
            "wrong, not the order", transform=bx.transAxes, fontsize=6.2,
            color=GREY, va="bottom")

    # ---- c. residual against the reference ---------------------------------
    for column, (colour, marker, label) in STYLE.items():
        values = np.array([number(r.get(column, "")) for r in rows])
        keep = np.isfinite(values) & np.isfinite(reference)
        if keep.sum() < 2:
            continue
        residual = values[keep] - reference[keep]
        cx.plot(reference[keep], residual, marker, ms=5.5, color=colour,
                markeredgecolor="black", markeredgewidth=0.4, alpha=0.85,
                label=label)
        if keep.sum() >= 4:
            slope, intercept = np.polyfit(reference[keep], residual, 1)
            span = np.array([reference[keep].min(), reference[keep].max()])
            cx.plot(span, slope * span + intercept, lw=1.0, color=colour,
                    alpha=0.55)
            lines.append(f"{label:28s} residual slope {slope:+.3f} "
                         f"(0 would be a constant offset)")
    cx.axhline(0, color="black", lw=0.8, ls=(0, (4, 3)))
    cx.set_xlabel("PLA15 QM reference (kcal mol$^{-1}$)")
    cx.set_ylabel("predicted minus reference (kcal mol$^{-1}$)")
    cx.set_title("$\\bf{c}$  Is the error an offset or a slope?", loc="left")
    cx.text(0.0, 1.008, "flat: a constant reference-state error. sloped: it "
            "grows with the interaction.", transform=cx.transAxes, fontsize=6.2,
            color=GREY, va="bottom")
    cx.legend(loc="upper right", fontsize=5.8)

    figure.text(0.0, -0.05,
                "PLA15, 15 protein-ligand systems prepared by miel_benchmarking. "
                "Reference is CCSD(T)/CBS for the additive component and\n"
                "B3LYP-D3/DZVP for the non-additive, on one fixed geometry per "
                "system with no waters. n = 15 sets every interval width here, "
                "and the\nenergies span 160 kcal/mol, so a high correlation is "
                "weaker evidence than the same number on a narrow range.",
                fontsize=6.4, color=GREY, ha="left", va="top", linespacing=1.6)
    figure.tight_layout(w_pad=2.4)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.out)
    plt.close(figure)

    Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    Path(args.report).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\n  wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
