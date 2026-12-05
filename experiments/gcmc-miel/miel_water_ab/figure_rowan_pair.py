"""Does holding a receptor rigid change the water network it predicts?

THE COMPARISON THIS MAKES POSSIBLE. Two GCMC campaigns over the same 32 A71EV2A
receptors, the same seed, the same 500 equilibration and 500 production cycles,
the same 200 ghosts, differing in exactly one setting: whether every protein
atom had its mass set to zero, or whether C-alpha were harmonically restrained
at k = 100 kJ/mol/nm^2 and everything else left free.

WHY IT MATTERS BEYOND THIS COHORT. Every docking-oriented water map in this
project was produced frozen, including 492 A71EV2A maps used downstream. A
frozen protein cannot respond to water, and real hydration sites are stabilised
by side chains turning to meet them. If the two protocols agree, that body of
work stands. If they do not, the size of the disagreement is the size of the
problem.

ONE POINT IS ONE RECEPTOR, and the comparison is PAIRED, so the resampling unit
is the receptor and a sign test over 32 is what the cohort supports.

PANEL a  the mean water count in the sphere, frozen against restrained, y = x.
PANEL b  the number of hydration sites found.
PANEL c  how far a site moves: for every frozen site, the distance to the
         nearest restrained site, pooled. A protocol change that only jitters
         positions looks different from one that finds different sites.
PANEL d  whether each run settled, which is a property of the protocol and not
         of the protein: the half-to-half drift in production for both.
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import sys

import numpy as np


def load(root):
    out = {}
    for d in sorted(pathlib.Path(root).iterdir()):
        sites_path, trace_path = d / "sites.csv", d / "trace.csv"
        if not sites_path.exists():
            continue
        with sites_path.open() as h:
            sites = list(csv.DictReader(h))
        if not sites:
            continue
        xyz = np.array([[float(s["x"]), float(s["y"]), float(s["z"])] for s in sites])
        occ = np.array([float(s["occupancy"]) for s in sites])
        drift, mean = float("nan"), float("nan")
        if trace_path.exists():
            with trace_path.open() as h:
                rows = list(csv.DictReader(h))
            key = next((k for k in rows[0] if "water" in k.lower()), None)
            if key:
                prod = np.array([float(r[key]) for r in rows
                                 if str(r.get("phase", "")).lower().startswith("prod")])
                if len(prod) > 20:
                    half = len(prod) // 2
                    drift = float(prod[half:].mean() - prod[:half].mean())
                    mean = float(prod.mean())
        out[d.name] = {"xyz": xyz, "occ": occ, "n": len(sites),
                       "drift": drift, "mean": mean}
    return out


def main() -> int:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.stats import binomtest, wilcoxon

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", required=True)
    parser.add_argument("--restrained", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--occupancy", type=float, default=0.5,
                        help="sites below this are excluded from the position "
                             "comparison, since a rarely wet site has a poorly "
                             "determined centre")
    args = parser.parse_args()

    matplotlib.rcParams.update({
        "figure.dpi": 170, "savefig.dpi": 300, "savefig.bbox": "tight",
        "font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titlepad": 11, "legend.frameon": False})

    a, b = load(args.frozen), load(args.restrained)
    shared = sorted(set(a) & set(b))
    if not shared:
        print("FAIL: no receptor present in both sets")
        return 1

    figure, axes = plt.subplots(1, 4, figsize=(17.2, 4.1))
    lines = [f"{len(shared)} receptors in both sets "
             f"({len(a)} frozen, {len(b)} restrained)"]

    def scatter(ax, key, label, title, letter):
        x = np.array([a[s][key] for s in shared], float)
        y = np.array([b[s][key] for s in shared], float)
        keep = np.isfinite(x) & np.isfinite(y)
        x, y = x[keep], y[keep]
        ax.plot(x, y, "o", ms=6, color="#0072B2", alpha=0.8, mec="white", mew=0.6)
        lo = min(x.min(), y.min()) * 0.92
        hi = max(x.max(), y.max()) * 1.05
        ax.plot([lo, hi], [lo, hi], "-", color="#333333", lw=1.0, zorder=0)
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
        ax.set_xlabel(f"frozen: {label}")
        ax.set_ylabel(f"C-alpha restrained: {label}")
        wins = int((y > x).sum())
        test = binomtest(wins, len(x), 0.5)
        try:
            paired = wilcoxon(y, x)
            pw = paired.pvalue
        except ValueError:
            pw = float("nan")
        ax.set_title(rf"$\bf{{{letter}}}$   {title}", loc="left")
        ax.text(0.0, 1.008, f"n = {len(x)}; restrained higher in {wins}, "
                f"sign test p = {test.pvalue:.3f}", transform=ax.transAxes,
                fontsize=6.9, color="#666666", va="bottom")
        lines.append(f"  {label}: frozen median {np.median(x):.1f}, restrained "
                     f"{np.median(y):.1f}, paired difference median "
                     f"{np.median(y - x):+.2f}, restrained higher in {wins} of "
                     f"{len(x)}, sign test p = {test.pvalue:.4f}, "
                     f"Wilcoxon p = {pw:.4f}")
        return x, y

    scatter(axes[0], "mean", "mean waters in the sphere", "how much water", "a")
    scatter(axes[1], "n", "hydration sites", "how many sites", "b")

    # ---- c: how far does a site move
    ax = axes[2]
    pooled, per_receptor = [], []
    for s in shared:
        ka = a[s]["occ"] >= args.occupancy
        kb = b[s]["occ"] >= args.occupancy
        if ka.sum() < 2 or kb.sum() < 2:
            continue
        xa, xb = a[s]["xyz"][ka], b[s]["xyz"][kb]
        d = np.sqrt(((xa[:, None, :] - xb[None]) ** 2).sum(-1)).min(1)
        pooled.append(d)
        per_receptor.append(np.median(d))
    pooled = np.concatenate(pooled) if pooled else np.array([])
    ax.hist(pooled, bins=40, color="#0072B2", alpha=0.75,
            edgecolor="white", linewidth=0.4)
    ax.axvline(np.median(pooled), color="#D55E00", lw=1.5, ls="--")
    ax.text(np.median(pooled), ax.get_ylim()[1] * 0.93,
            f"  median {np.median(pooled):.2f} $\\AA$", fontsize=7.5,
            color="#D55E00", va="top")
    ax.set_xlabel("distance from a frozen site to the nearest restrained site ($\\AA$)")
    ax.set_ylabel(f"sites (occupancy $\\geq$ {args.occupancy})")
    ax.set_title(r"$\bf{c}$   do the sites move or change", loc="left")
    ax.text(0.0, 1.008, f"{len(pooled)} sites over "
            f"{len(per_receptor)} receptors; beyond about 1.4 $\\AA$ it is a "
            f"different site, not a shifted one", transform=ax.transAxes,
            fontsize=6.9, color="#666666", va="bottom")
    lines.append(f"  site displacement: median {np.median(pooled):.2f} A, "
                 f"p90 {np.percentile(pooled, 90):.2f} A, "
                 f"{100 * np.mean(pooled > 1.4):.0f}% beyond 1.4 A")

    # ---- d: did each protocol settle
    ax = axes[3]
    da = np.array([a[s]["drift"] for s in shared], float)
    db = np.array([b[s]["drift"] for s in shared], float)
    keep = np.isfinite(da) & np.isfinite(db)
    bins = np.linspace(-4, 4, 33)
    ax.hist(da[keep], bins=bins, alpha=0.62, color="#56B4E9", label="frozen",
            edgecolor="white", linewidth=0.4)
    ax.hist(db[keep], bins=bins, alpha=0.62, color="#D55E00",
            label="C-alpha restrained", edgecolor="white", linewidth=0.4)
    for limit in (-0.5, 0.5):
        ax.axvline(limit, color="#333333", lw=0.9, ls=":")
    ax.text(0.5, 0.97, " settled\n within\n 0.5", transform=ax.get_yaxis_transform(),
            fontsize=7, color="#333333", va="top", ha="left")
    ax.set_xlabel("half-to-half drift in production (waters)")
    ax.set_ylabel("receptors")
    ax.set_title(r"$\bf{d}$   unfreezing costs settling", loc="left")
    sa = int((np.abs(da[keep]) <= 0.5).sum()); sb = int((np.abs(db[keep]) <= 0.5).sum())
    ax.text(0.0, 1.008, f"settled: frozen {sa} of {keep.sum()}, restrained "
            f"{sb} of {keep.sum()}", transform=ax.transAxes, fontsize=6.9,
            color="#666666", va="bottom")
    ax.legend(fontsize=7.5, loc="upper left")
    lines.append(f"  settled within 0.5 waters: frozen {sa} of {int(keep.sum())}, "
                 f"restrained {sb} of {int(keep.sum())}")

    figure.text(0.0, -0.05,
                f"{len(shared)} A71EV2A receptors, the Rowan 32, all carrying "
                f"experimental pK_D from 5.03 to 7.94. Both campaigns: 500 "
                f"equilibration and 500 production cycles, 200 ghosts, 8 A sphere, "
                f"seed 20260919. They differ in one setting: every protein atom at "
                f"zero mass, against C-alpha restrained at k = 100 kJ mol$^{{-1}}$ "
                f"nm$^{{-2}}$ with side chains free. Jobs 81083 and 81115. "
                f"Resampling unit: the receptor.",
                fontsize=6.9, color="#666666", ha="left", va="top")
    figure.tight_layout(w_pad=2.4)
    pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.out)
    plt.close(figure)

    pathlib.Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(args.report).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
