"""Where a GCMC water count stops rising, by three published methods rather than one.

WHY NOT THE TEST THIS PROJECT WAS USING. It compared the mean of the first half
of production with the second and called a gap above 3 waters unsettled. That
threshold was picked, not derived, and the comparison can only say afterwards
that equilibration was too short; it cannot say how short.

THREE METHODS, AND THEY DISAGREE IN KNOWN WAYS.

  pyMSER       White's Marginal Standard Error Rule. Chosen first because it was
               validated on GCMC UPTAKE CURVES, which is this observable exactly:
               a count against cycle. Ceriotti-style equilibration detection on
               an adsorption isotherm and a water count in a sphere are the same
               statistic. JCTC 20(19):8559, 2024, github.com/IBM/pymser.
  RED          the same MSER family with autocorrelation handled, plus Geyer's
               initial-sequence estimators. Its own paper reports that the
               initial-sequence variants OVER-DISCARD, sometimes more than half
               the data, and that uncorrelated MSER truncates early and biases,
               so the window method at sqrt(N) is the one it recommends.
               JCTC 21(1):88, 2025, github.com/fjclark/red.
  pymbar       Chodera's maximum effective sample size, the incumbent. RED finds
               it agrees with marginal standard error on 81 percent of cases.

REPORTING ALL THREE IS THE POINT. A truncation point the three agree on is a
property of the data. One they disagree on is a property of the estimator, and
this project has been burned by a single estimator before: `relate` wrote
`method` into its output and dispatched on nothing, so `spearman` computed
Pearson for a while.

WHAT NONE OF THEM CAN DO, STATED SO IT IS NOT ASSUMED AWAY. RED's paper is
explicit: "All methods tested are not generally useful for detecting
insufficient sampling." They locate a truncation point in a series that DID
equilibrate. They cannot tell a settled pocket from a blocked one, and at the
acceptance rates here, 0.000875 to 0.00462, that is the distinction that
matters. A flat count can mean the pocket filled or that insertion became
impossible, and only a second seed or a different sampler separates those.
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np


def by_pymser(counts):
    import pymser
    try:
        result = pymser.equilibrate(np.asarray(counts, float), LLM=False,
                                    batch_size=1, ADF_test=False,
                                    uncertainty="uSD", print_results=False)
        return int(result["t0"]), float(result["average"])
    except Exception as error:                              # noqa: BLE001
        return None, f"{type(error).__name__}: {error}"[:120]


def by_red(counts):
    """RED's recommended window method, size sqrt(N)."""
    try:
        from red import detect_equilibration_window
        index, _, _ = detect_equilibration_window(np.asarray(counts, float),
                                                  method="min_sse")
        return int(index), None
    except Exception as error:                              # noqa: BLE001
        try:
            import red
            names = [n for n in dir(red) if "equil" in n.lower()]
            return None, f"no usable entry point; red exposes {names}"
        except Exception:
            return None, f"{type(error).__name__}: {error}"[:120]


def by_pymbar(counts):
    from pymbar import timeseries
    try:
        t0, g, neff = timeseries.detect_equilibration(np.asarray(counts, float))
        return int(t0), float(neff)
    except Exception as error:                              # noqa: BLE001
        return None, f"{type(error).__name__}: {error}"[:120]


def main() -> int:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--equil-dir", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--figure", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--settled", default="2XB8,3PE2",
                        help="structures that passed the old drift test at 60 "
                             "cycles, carried as controls")
    args = parser.parse_args()

    matplotlib.rcParams.update({
        "figure.dpi": 200, "savefig.dpi": 400, "savefig.bbox": "tight",
        "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
        "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False,
        "axes.titlelocation": "left", "axes.titlepad": 13,
    })
    GREY = "#666666"
    settled = {s.strip() for s in args.settled.split(",") if s.strip()}

    traces = sorted(pathlib.Path(args.equil_dir).glob("*/trace.csv"))
    rows, lines, curves = [], [], {}
    for path in traces:
        code = path.parent.name
        frame = pd.read_csv(path)
        equil = frame[frame.phase == "equil"].n_waters_in_sphere.to_numpy(float)
        prod = frame[frame.phase == "prod"].n_waters_in_sphere.to_numpy(float)
        if len(equil) < 20:
            lines.append(f"{code}: {len(equil)} equilibration cycles, too few")
            continue
        curves[code] = (equil, prod)

        # The whole run, equilibration then production, as one series. A method
        # told only about production cannot find a truncation point inside the
        # part that was already discarded, which is where the answer is.
        whole = np.concatenate([equil, prod])
        row = {"code": code, "n_equil": len(equil), "n_prod": len(prod),
               "control": code in settled,
               "mean_first_60": float(equil[:60].mean()),
               "mean_last_20_equil": float(equil[-20:].mean()),
               "mean_prod": float(prod.mean())}
        for name, fn in (("pymser", by_pymser), ("red", by_red),
                         ("pymbar", by_pymbar)):
            index, extra = fn(whole)
            row[f"{name}_t0"] = index
            row[f"{name}_note"] = extra if index is None else ""
        rows.append(row)

        cycles = [row.get(f"{n}_t0") for n in ("pymser", "red", "pymbar")]
        shown = ", ".join(f"{n} {row.get(f'{n}_t0')}" for n in
                          ("pymser", "red", "pymbar"))
        tag = "control, passed at 60" if code in settled else "refused at 60"
        lines.append(f"{code} [{tag}]: truncation cycle by {shown}; "
                     f"equil mean first 60 {row['mean_first_60']:.1f}, "
                     f"last 20 {row['mean_last_20_equil']:.1f}, "
                     f"production {row['mean_prod']:.1f}")

    table = pd.DataFrame(rows)
    pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out, index=False)

    header = []
    if len(table):
        usable = [c for c in ("pymser_t0", "red_t0", "pymbar_t0")
                  if table[c].notna().any()]
        header.append(f"{len(table)} traces, {len(usable)} of 3 methods returned "
                      f"a truncation point")
        for column in usable:
            values = table[column].dropna()
            header.append(f"  {column[:-3]:8s} median {values.median():.0f} "
                          f"cycles, range {values.min():.0f} to {values.max():.0f}")
        if table.control.any() and (~table.control).any():
            for column in usable:
                a = table.loc[table.control, column].dropna()
                b = table.loc[~table.control, column].dropna()
                if len(a) and len(b):
                    header.append(
                        f"  {column[:-3]:8s} controls {a.median():.0f} vs "
                        f"refused {b.median():.0f} cycles")
        header.append("")
        header.append("NONE of these detects insufficient sampling (RED, JCTC "
                      "21(1):88). At 0.1 percent acceptance a flat count cannot "
                      "be told from a blocked pocket by any of them.")
        header.append("")

    text = "\n".join(header + lines)
    pathlib.Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(args.report).write_text(text + "\n")
    print(text)

    # ---- the curves, with each method's verdict marked ---------------------
    if curves:
        n = len(curves)
        figure, axes = plt.subplots(1, n, figsize=(3.1 * n, 3.2), squeeze=False)
        colours = {"pymser": "#D55E00", "red": "#0072B2", "pymbar": "#009E73"}
        for ax, (code, (equil, prod)) in zip(axes[0], curves.items()):
            whole = np.concatenate([equil, prod])
            ax.plot(np.arange(len(equil)), equil, lw=0.9, color="#444444",
                    label="equilibration")
            ax.plot(np.arange(len(equil), len(whole)), prod, lw=0.9,
                    color="#999999", label="production")
            ax.axvline(60, color="black", lw=0.8, ls=(0, (4, 3)))
            ax.text(62, ax.get_ylim()[0], " 60, the old length", fontsize=5.6,
                    color=GREY, rotation=90, va="bottom")
            row = table[table.code == code]
            if len(row):
                for name, colour in colours.items():
                    value = row.iloc[0].get(f"{name}_t0")
                    if value == value and value is not None:
                        ax.axvline(float(value), color=colour, lw=1.1, alpha=0.85)
            ax.set_title(f"$\\bf{{{code}}}$" +
                         ("  control" if code in settled else "  refused at 60"),
                         loc="left")
            ax.set_xlabel("cycle")
            ax.set_ylabel("waters in the 8 A sphere")
        handles = [plt.Line2D([], [], color=c, lw=1.2, label=n)
                   for n, c in colours.items()]
        figure.legend(handles=handles, loc="lower center", ncol=3,
                      bbox_to_anchor=(0.5, -0.06))
        figure.text(0.0, -0.08, "Grand canonical water, 240 equilibration cycles "
                    "at 2 ps and 250 production cycles at 0.8 ps. Coloured lines "
                    "are each method's truncation point on the whole series; the "
                    "dashed line is the 60 cycles every earlier run used.",
                    fontsize=6.4, color=GREY, ha="left", va="top")
        figure.tight_layout(w_pad=2.0)
        pathlib.Path(args.figure).parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(args.figure)
        plt.close(figure)
        print(f"\n  wrote {args.figure}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
