"""Water occupancy per structure, beside the filling curve that produced it.

WHY THE TWO BELONG ON ONE PANEL. An occupancy is a fraction of production
samples, and it means nothing until you know the run had settled: a pocket
still filling assigns low occupancies to sites that would have been wet had the
run continued, so the network looks sparser than it is and the sparsity looks
like physics. Drawing the count trace inside the same panel puts the evidence
for the number next to the number.

WHAT ONE POINT IS. One site of one structure, ranked by occupancy. The curve is
therefore a ranked distribution, not a time series, and its shape is the
question: a pocket with a few tightly held waters gives a steep shoulder and a
long tail, while one with diffuse density gives a straight line. The horizontal
rules are the thresholds the A/B builds networks at, so the count above each is
the size of the network that threshold produces.

INSET, THE FILLING CURVE. Equilibration and production are drawn in different
colours because they use different move rates and are not one series. The
half-to-half drift in production is printed: a value near zero is the licence
to read the occupancies at all.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import sys
import textwrap

import numpy as np

THRESHOLDS = (0.9, 0.7, 0.5, 0.3)


def read_run(directory):
    sites_path = directory / "sites.csv"
    if not sites_path.exists():
        return None
    with sites_path.open() as handle:
        sites = list(csv.DictReader(handle))
    if not sites:
        return None
    occupancy = np.sort(np.array([float(s["occupancy"]) for s in sites]))[::-1]
    trace, phase = None, None
    trace_path = directory / "trace.csv"
    if trace_path.exists():
        with trace_path.open() as handle:
            rows = list(csv.DictReader(handle))
        if rows:
            key = next((k for k in rows[0]
                        if "water" in k.lower() or k.lower() == "n"), None)
            if key:
                trace = np.array([float(r[key]) for r in rows
                                  if r[key] not in ("", "nan")])
                phase = np.array([str(r.get("phase", "prod")).lower()[:4]
                                  for r in rows if r[key] not in ("", "nan")])
    ghosts = float("nan")
    timing_path = directory / "timing.json"
    if timing_path.exists():
        record = json.loads(timing_path.read_text())
        ghosts = float(record.get("n_ghosts", float("nan")))
    return {"name": directory.name, "occupancy": occupancy, "trace": trace,
            "phase": phase, "ghosts": ghosts}


def main() -> int:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gcmc-root", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--columns", type=int, default=5)
    args = parser.parse_args()

    matplotlib.rcParams.update({
        "figure.dpi": 170, "savefig.dpi": 300, "savefig.bbox": "tight",
        "font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titlepad": 5,
        "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7})

    root = pathlib.Path(args.gcmc_root)
    runs = [r for r in (read_run(d) for d in sorted(root.iterdir()) if d.is_dir())
            if r is not None]
    if not runs:
        print(f"FAIL: no readable runs under {root}")
        return 1

    columns = min(args.columns, len(runs))
    rows = math.ceil(len(runs) / columns)
    # A fixed strip of height for the header, so a one-row figure does not
    # have its caption written over its own title. Scaling the header with the
    # number of rows is what caused that: at rows = 1 there is no room above.
    header = 1.15
    figure, axes = plt.subplots(rows, columns,
                                figsize=(2.7 * columns, 2.5 * rows + header),
                                squeeze=False)
    lines = [f"{len(runs)} structures under {root}", ""]
    lines.append(f"  {'structure':<11}{'sites':>7}" +
                 "".join(f"{f'>={t}':>8}" for t in THRESHOLDS) +
                 f"{'mean H2O':>10}{'drift':>8}")

    for index, run in enumerate(runs):
        ax = axes[index // columns][index % columns]
        occupancy = run["occupancy"]
        ax.plot(np.arange(1, len(occupancy) + 1), occupancy, "-", lw=1.6,
                color="#0072B2")
        ax.fill_between(np.arange(1, len(occupancy) + 1), occupancy, 0,
                        color="#0072B2", alpha=0.13)
        counts = []
        for threshold, colour in zip(THRESHOLDS,
                                     ("#D55E00", "#E69F00", "#009E73", "#999999")):
            above = int((occupancy >= threshold).sum())
            counts.append(above)
            ax.axhline(threshold, color=colour, lw=0.8, ls="--", alpha=0.75)
            if above:
                # Placed where the curve crosses the rule rather than at the
                # right edge, which put the two highest labels behind the
                # inset. The crossing is at x = the count, so the position
                # carries the same number the label does.
                ax.text(above + len(occupancy) * 0.012, threshold + 0.015,
                        f"{above}", fontsize=6.4, color=colour, ha="left",
                        va="bottom", fontweight="bold")
        ax.set_ylim(0, 1.04)
        ax.set_xlim(1, max(len(occupancy), 2))
        ax.set_title(run["name"], loc="left", fontsize=9, fontweight="bold")
        if index % columns == 0:
            ax.set_ylabel("occupancy")
        if index // columns == rows - 1:
            ax.set_xlabel("site, ranked")

        drift = float("nan")
        if run["trace"] is not None and len(run["trace"]) > 20:
            inset = ax.inset_axes([0.42, 0.55, 0.55, 0.40])
            trace, phase = run["trace"], run["phase"]
            cycles = np.arange(len(trace))
            for label, colour in (("prod", "#CC79A7"), ("equi", "#56B4E9")):
                keep = phase == label if phase is not None else np.ones(len(trace), bool)
                if keep.any():
                    inset.plot(cycles[keep], trace[keep], "-", lw=0.9, color=colour)
            production = trace[phase == "prod"] if phase is not None else trace
            if len(production) > 20:
                half = len(production) // 2
                drift = float(production[half:].mean() - production[:half].mean())
            if math.isfinite(run["ghosts"]):
                inset.axhline(run["ghosts"], color="#D55E00", lw=0.8, ls=":")
            inset.tick_params(labelsize=5.2, length=2, pad=1)
            inset.set_title(f"waters, drift {drift:+.2f}", fontsize=5.6,
                            loc="left", pad=2,
                            color="#333333" if abs(drift) <= 0.5 else "#D55E00")
            for side in ("top", "right"):
                inset.spines[side].set_visible(False)

        mean_waters = (float(np.mean(run["trace"][run["phase"] == "prod"]))
                       if run["trace"] is not None and run["phase"] is not None
                       and (run["phase"] == "prod").any() else float("nan"))
        lines.append(f"  {run['name']:<11}{len(occupancy):>7}"
                     + "".join(f"{c:>8}" for c in counts)
                     + f"{mean_waters:>10.1f}{drift:>+8.2f}")

    for index in range(len(runs), rows * columns):
        axes[index // columns][index % columns].set_axis_off()

    # The caption is wrapped to two lines rather than run across the whole
    # figure: at five columns it was a single 480-character line, which is
    # wider than anything a reader tracks back to the start of. The width is
    # taken from the figure's own size so it stays two lines when the number of
    # columns changes, and the header grows if it cannot.
    caption = (
        "Each curve is one structure's hydration sites ranked by occupancy, "
        "the fraction of production samples holding a water. Dashed rules are "
        "the thresholds the water A/B builds networks at, labelled with how "
        "many sites clear each. Inset: waters per cycle, equilibration in "
        "blue and production in pink, with the half-to-half drift; an orange "
        "title means the pocket was still filling. Dotted orange line is the "
        "ghost supply.")
    fits = int(2.7 * columns * 21.5)          # characters per inch at 6.6 pt
    wrapped = textwrap.fill(caption, width=min(len(caption) // 2 + 20, fits))
    header += 0.16 * max(wrapped.count("\n") - 1, 0)

    total = 2.5 * rows + header
    figure.set_size_inches(2.7 * columns, total)
    figure.tight_layout(h_pad=2.2, w_pad=1.6,
                        rect=(0.0, 0.0, 1.0, 1.0 - header / total))
    figure.suptitle("GCMC water occupancy per structure", x=0.0, ha="left",
                    fontsize=11.5, fontweight="bold",
                    y=1.0 - 0.10 * header / total)
    figure.text(0.0, 1.0 - 0.40 * header / total, wrapped, fontsize=6.6,
                color="#666666", ha="left", va="top", linespacing=1.6)
    pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.out)
    plt.close(figure)

    report = pathlib.Path(args.report)
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
