"""GCMC on against GCMC off, one point per edge and replicate.

The scatter is the result. If the sampler changes nothing the points sit on the
identity line inside the band the replicate noise already occupies, and the two
panels say so at a glance: the left panel is the paired free energy, the right
is the per-edge difference against the endpoint hydration change that selected
the edges.

The band is drawn from a number measured before this ran, not from these points:
the median per-edge range between three replicates of one protocol on this
network is 0.33 kcal/mol and the 90th percentile is 1.69. A point inside the
band is not evidence of agreement and a point outside it is not yet evidence of
an effect; the band is what the difference has to clear before it is worth
discussing.
"""

import argparse, csv, sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

#: Measured on this network, three replicates of one protocol, 51 edges.
#: FEP_SCATTER_DIAGNOSIS.md.
REPLICATE_MEDIAN = 0.33
REPLICATE_P90 = 1.69
EXPT_RANGE_KCAL = 3.97

#: `unselected` is every edge of the 51-edge campaign that was not one of the
#: six chosen on endpoint hydration change. It carries no `hydration_z`, so it
#: appears in the paired panel and not in the mechanism panel, which is the
#: same rule `claimcheck` applies to G2: a row with no x is not a point.
COLOUR = {"high": "#B4472C", "null": "#3E6B8A", "unselected": "#9AA0A6"}
ORDER = ("unselected", "null", "high")


def num(v):
    try:
        f = float(v)
        return f if f == f else None
    except (TypeError, ValueError):
        return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pairs"); ap.add_argument("--edges")
    ap.add_argument("--out"); ap.add_argument("--report")
    a = ap.parse_args()

    lines = []
    def say(s):
        print(s); lines.append(s)

    pairs = list(csv.DictReader(open(a.pairs, newline="")))
    edges = list(csv.DictReader(open(a.edges, newline="")))
    say(f"{len(pairs)} paired edge-replicates, {len(edges)} edges")

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.2, 5.0))

    # ---- left: the paired scatter ----
    xs = [num(r["ddg_off"]) for r in pairs]
    ys = [num(r["ddg_on"]) for r in pairs]
    ok = [i for i, (x, y) in enumerate(zip(xs, ys)) if x is not None and y is not None]
    if ok:
        lo = min(min(xs[i] for i in ok), min(ys[i] for i in ok)) - 0.6
        hi = max(max(xs[i] for i in ok), max(ys[i] for i in ok)) + 0.6
    else:
        lo, hi = -3.0, 3.0

    ax.fill_between([lo, hi], [lo - REPLICATE_P90, hi - REPLICATE_P90],
                    [lo + REPLICATE_P90, hi + REPLICATE_P90],
                    color="0.88", zorder=0,
                    label=f"replicate 90th pct, {REPLICATE_P90} kcal/mol")
    ax.fill_between([lo, hi], [lo - REPLICATE_MEDIAN, hi - REPLICATE_MEDIAN],
                    [lo + REPLICATE_MEDIAN, hi + REPLICATE_MEDIAN],
                    color="0.78", zorder=0,
                    label=f"replicate median, {REPLICATE_MEDIAN} kcal/mol")
    ax.plot([lo, hi], [lo, hi], "k-", lw=1.0, zorder=1)

    for role in ORDER:
        i = [j for j in ok if pairs[j]["role"] == role]
        if i:
            ax.scatter([xs[j] for j in i], [ys[j] for j in i], s=64,
                       c=COLOUR[role], edgecolor="white", linewidth=0.8, zorder=3,
                       label=(f"{role} hydration change, n={len(i)}"
                              if role != "unselected"
                              else f"not selected on hydration, n={len(i)}"))
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel("relative binding free energy, GCMC off / kcal mol$^{-1}$")
    ax.set_ylabel("relative binding free energy, GCMC on / kcal mol$^{-1}$")
    ax.set_title("Does the sampler change the answer?", fontsize=11)
    ax.legend(fontsize=7.5, loc="upper left", framealpha=0.95)

    # ---- right: does it change it where the water moves? ----
    z = [num(r["hydration_z"]) for r in edges]
    d = [num(r["abs_arm_diff"]) for r in edges]
    j = [i for i in range(len(edges)) if z[i] is not None and d[i] is not None]
    for role in ORDER:
        i = [k for k in j if edges[k]["role"] == role]
        if i:
            bx.scatter([z[k] for k in i], [d[k] for k in i], s=90, c=COLOUR[role],
                       edgecolor="white", linewidth=0.8, zorder=3, label=role)
    for k in j:
        bx.annotate(edges[k]["edge"].replace("_to_", "→").replace("x", ""),
                    (z[k], d[k]), fontsize=6.5, xytext=(4, 4),
                    textcoords="offset points", color="0.35")
    bx.axhline(REPLICATE_MEDIAN, color="0.55", ls="--", lw=1.0,
               label=f"replicate median {REPLICATE_MEDIAN}")
    bx.axhline(REPLICATE_P90, color="0.75", ls=":", lw=1.0,
               label=f"replicate 90th pct {REPLICATE_P90}")
    bx.set_xlabel("endpoint hydration change, largest z over 17 neighbourhoods")
    bx.set_ylabel("|GCMC on $-$ GCMC off| / kcal mol$^{-1}$")
    bx.set_title("Does it change it where the water moves?", fontsize=11)
    if j:
        bx.legend(fontsize=7.5, loc="upper left", framealpha=0.95)

    n_edges = len({r["edge"] for r in pairs}) if pairs else 0
    fig.suptitle(
        f"Loch GCMC inside the FEP: EV-A71 2A pyrrolidine series, "
        f"{n_edges} edges, {len(pairs)} paired edge-replicates, "
        f"2.5 ns x 11 lambda windows",
        fontsize=10.5, y=0.985)
    fig.text(0.5, 0.012,
             "Edges chosen BEFORE running, three at the top of the endpoint "
             "hydration-change distribution and three at the bottom. Bands are the "
             "measured replicate spread of one protocol on this network, not an "
             "uncertainty on these points.",
             ha="center", fontsize=7.2, color="0.35")
    fig.tight_layout(rect=(0, 0.035, 1, 0.955))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=180)
    say(f"wrote {a.out}")

    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
