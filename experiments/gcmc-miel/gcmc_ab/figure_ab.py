"""The 48-edge A/B, drawn: the effect on the same axes as its own nulls.

Two figures, and both put the controls where a reader cannot miss them.

`ab_free_energy.png` asks whether the sampler changes the free energy. One point
per edge and replicate against the identity line; then the per-edge difference
plotted against the FREE-LEG difference on the same edge, which is the same
quantity measured on a leg neither arm samples water in and is therefore seed
noise by construction; then the difference against the within-arm replicate
range; then every edge ranked by its difference with the free-leg null drawn
through it.

`ab_closure.png` asks whether the sampler makes the network more internally
consistent. |closure| on against |closure| off, one point per independent cycle
on the ONE basis both arms are scored on; the per-cycle distributions beside the
permutation null; the improvement per cycle with the within-arm replicate spread
as its error bar; and the observed closure against what the stated MBAR
uncertainties predict.

Points, never their mean. The dataset and its size are on the figure because a
figure travels away from its paragraph, and this project has been caught three
times by exactly that.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt        # noqa: E402
import numpy as np                     # noqa: E402

ON, OFF = "#B4472C", "#3E6B8A"
NULLC, PERM = "#7A9E7E", "0.62"
COLOUR = {"high": "#B4472C", "null": "#3E6B8A", "unselected": "#9AA0A6"}
ORDER = ("unselected", "null", "high")


def num(v):
    try:
        f = float(v)
        return f if f == f else None
    except (TypeError, ValueError):
        return None


def read(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--edges", required=True)
    ap.add_argument("--cycle-pairs", required=True)
    ap.add_argument("--cycles", required=True)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--topology", required=True)
    ap.add_argument("--out-free-energy", required=True)
    ap.add_argument("--out-closure", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()

    lines = []

    def say(s):
        print(s)
        lines.append(s)

    pairs = read(a.pairs)
    edges = read(a.edges)
    cpairs = read(a.cycle_pairs)
    cycles = read(a.cycles)
    summary = read(a.summary)
    topo = read(a.topology)
    n_edges = len({r["edge"] for r in pairs})
    say(f"{len(pairs)} paired edge-replicates over {n_edges} edges; "
        f"{len(cpairs)} independent cycles")

    # THE TWO SIZES ARE DIFFERENT AND BOTH GO ON THE FIGURE. An edge missing
    # from one replicate still pairs in the others, so the free-energy table is
    # wider than the edge set every arm-replicate shares, and only the shared
    # set can carry a basis all six are scored on.
    basis_edges = summary[0]["n_edges_in_basis"] if summary else "?"
    basis_lig = summary[0]["n_ligands_in_basis"] if summary else "?"
    reach = next((r["n_ligands"] for r in topo if r["network"] == "reachable"), "?")
    stamp_fe = (f"EV-A71 2A pyrrolidine series, {n_edges} edges paired in both "
                f"arms of {reach}-ligand reachable network, "
                f"3 replicates per arm, 2.5 ns x 11 lambda windows")
    stamp_cl = (f"EV-A71 2A pyrrolidine series, {basis_lig} ligands, "
                f"{basis_edges} edges common to all six arm-replicates, "
                f"{len(cpairs)} independent cycles, 2.5 ns x 11 lambda windows")

    # =====================================================================
    # FIGURE 1: the free energy
    # =====================================================================
    fig, ax = plt.subplots(2, 2, figsize=(12.4, 9.6))
    (p1, p2), (p3, p4) = ax

    # --- paired free energy, one point per edge-replicate -----------------
    xs = [num(r["ddg_off"]) for r in pairs]
    ys = [num(r["ddg_on"]) for r in pairs]
    ok = [i for i in range(len(pairs)) if xs[i] is not None and ys[i] is not None]
    lo = min(min(xs[i] for i in ok), min(ys[i] for i in ok)) - 0.5
    hi = max(max(xs[i] for i in ok), max(ys[i] for i in ok)) + 0.5
    p1.plot([lo, hi], [lo, hi], "k-", lw=1.0, zorder=1)
    for role in ORDER:
        i = [j for j in ok if pairs[j]["role"] == role]
        if i:
            p1.scatter([xs[j] for j in i], [ys[j] for j in i], s=46,
                       c=COLOUR[role], edgecolor="white", linewidth=0.6, zorder=3,
                       label=(f"{role} hydration change, n={len(i)}"
                              if role != "unselected"
                              else f"not selected on hydration, n={len(i)}"))
    p1.set_xlim(lo, hi)
    p1.set_ylim(lo, hi)
    p1.set_xlabel("$\\Delta\\Delta G$, GCMC off / kcal mol$^{-1}$")
    p1.set_ylabel("$\\Delta\\Delta G$, GCMC on / kcal mol$^{-1}$")
    p1.set_title("A. Does the sampler change the answer?\n"
                 "one point per edge and replicate, identity line", fontsize=10)
    p1.legend(fontsize=7.5, loc="upper left", framealpha=0.95)

    # --- the effect against its own null ----------------------------------
    d = [num(r["arm_diff"]) for r in edges]
    fd = [num(r["free_arm_diff"]) for r in edges]
    j = [i for i in range(len(edges)) if d[i] is not None and fd[i] is not None]
    m = max(max(abs(d[i]) for i in j), max(abs(fd[i]) for i in j)) * 1.1
    p2.plot([-m, m], [-m, m], "k-", lw=0.9, zorder=1)
    p2.axhline(0, color="0.8", lw=0.8, zorder=0)
    p2.axvline(0, color="0.8", lw=0.8, zorder=0)
    for role in ORDER:
        i = [k for k in j if edges[k]["role"] == role]
        if i:
            p2.scatter([fd[k] for k in i], [d[k] for k in i], s=54, c=COLOUR[role],
                       edgecolor="white", linewidth=0.6, zorder=3, label=role)
    p2.set_xlim(-m, m)
    p2.set_ylim(-m, m)
    p2.set_xlabel("free leg, GCMC on $-$ off / kcal mol$^{-1}$\n"
                  "NEITHER ARM SAMPLES WATER HERE: this axis is the seed")
    p2.set_ylabel("binding, GCMC on $-$ off / kcal mol$^{-1}$")
    p2.set_title("B. The effect against its own null\n"
                 "a point on the identity line moved no more than the seed did",
                 fontsize=10)
    p2.legend(fontsize=7.5, loc="upper left", framealpha=0.95)

    # --- the effect against the replicate range ---------------------------
    ad = [num(r["abs_arm_diff"]) for r in edges]
    rr = [num(r["replicate_range"]) for r in edges]
    j = [i for i in range(len(edges)) if ad[i] is not None and rr[i] is not None]
    m = max(max(ad[i] for i in j), max(rr[i] for i in j)) * 1.1
    p3.plot([0, m], [0, m], "k-", lw=0.9, zorder=1,
            label="equal: the arms differ by what one arm differs from itself")
    for role in ORDER:
        i = [k for k in j if edges[k]["role"] == role]
        if i:
            p3.scatter([rr[k] for k in i], [ad[k] for k in i], s=54, c=COLOUR[role],
                       edgecolor="white", linewidth=0.6, zorder=3, label=role)
    p3.set_xlim(0, m)
    p3.set_ylim(0, m)
    p3.set_xscale("symlog", linthresh=0.1)
    p3.set_yscale("symlog", linthresh=0.1)
    p3.set_xlabel("within-arm replicate range / kcal mol$^{-1}$")
    p3.set_ylabel("|GCMC on $-$ off| / kcal mol$^{-1}$")
    p3.set_title("C. G3: is the effect the replicate spread under another name?\n"
                 "points below the line moved less between arms than between seeds",
                 fontsize=10)
    p3.legend(fontsize=7.2, loc="upper left", framealpha=0.95)

    # --- every edge, ranked, with the null through it ---------------------
    j = sorted([i for i in range(len(edges)) if d[i] is not None], key=lambda i: d[i])
    p4.axhline(0, color="0.7", lw=1.0)
    p4.scatter(range(len(j)), [d[i] for i in j], s=44, c=ON, edgecolor="white",
               linewidth=0.6, zorder=3, label="binding, on $-$ off")
    p4.scatter(range(len(j)), [fd[i] for i in j], s=30, c=NULLC, marker="s",
               edgecolor="white", linewidth=0.5, zorder=2,
               label="free leg, on $-$ off (the null)")
    p4.set_xlabel(f"edge, ranked by the binding difference (n = {len(j)})")
    p4.set_ylabel("GCMC on $-$ off / kcal mol$^{-1}$")
    p4.set_yscale("symlog", linthresh=0.5)
    p4.set_title("D. Every edge, with the null drawn through it", fontsize=10)
    p4.legend(fontsize=7.5, loc="upper left", framealpha=0.95)

    fig.suptitle("Loch GCMC inside the FEP, against a genuine GCMC-off control\n"
                 + stamp_fe, fontsize=10.5, y=0.985)
    fig.text(0.5, 0.011,
             "The control is FEP_GCMC=0 on the same somd2_2.5ns.yaml, verified per "
             "run from its own bound-leg signature and config digest.\n"
             f"Intervals resample EDGES, n = {n_edges}, not the {len(pairs)} rows.",
             ha="center", fontsize=7.2, color="0.35")
    fig.tight_layout(rect=(0, 0.028, 1, 0.948))
    Path(a.out_free_energy).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out_free_energy, dpi=170)
    plt.close(fig)
    say(f"wrote {a.out_free_energy}")

    # =====================================================================
    # FIGURE 2: cycle closure
    # =====================================================================
    fig, ax = plt.subplots(2, 2, figsize=(12.4, 9.6))
    (q1, q2), (q3, q4) = ax

    con = [num(r["abs_closure_gcmc_on"]) for r in cpairs]
    coff = [num(r["abs_closure_gcmc_off"]) for r in cpairs]
    cperm = [num(r["abs_closure_permuted"]) for r in cpairs]
    imp = [num(r["improvement"]) for r in cpairs]
    spread = [num(r["within_arm_spread"]) for r in cpairs]
    clen = [num(r["cycle_length"]) for r in cpairs]

    m = max(max(con), max(coff)) * 1.15
    q1.plot([0, m], [0, m], "k-", lw=1.0, zorder=1)
    sc = q1.scatter(coff, con, s=[26 + 22 * c for c in clen], c=clen,
                    cmap="viridis", edgecolor="white", linewidth=0.7, zorder=3)
    plt.colorbar(sc, ax=q1, label="edges in the cycle")
    q1.set_xlim(0, m)
    q1.set_ylim(0, m)
    q1.set_xlabel("|cycle closure|, GCMC off / kcal mol$^{-1}$")
    q1.set_ylabel("|cycle closure|, GCMC on / kcal mol$^{-1}$")
    q1.set_title("A. Does GCMC make the network more consistent?\n"
                 "one point per independent cycle; BELOW the line is better",
                 fontsize=10)

    # --- the distributions, points not means, with both nulls -------------
    groups = [("GCMC off", coff, OFF), ("GCMC on", con, ON),
              ("permuted edges\n(the null)", cperm, PERM)]
    rng = np.random.default_rng(0)
    for i, (name, v, col) in enumerate(groups):
        q2.scatter(np.full(len(v), i) + rng.uniform(-0.13, 0.13, len(v)), v,
                   s=42, c=col, edgecolor="white", linewidth=0.6, zorder=3)
        q2.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color="k", lw=2.0,
                zorder=4)
        q2.annotate(f"median {np.median(v):.3f}", (i, np.median(v)),
                    xytext=(0, -16), textcoords="offset points", ha="center",
                    fontsize=8)
    q2.set_xticks(range(len(groups)))
    q2.set_xticklabels([g[0] for g in groups], fontsize=9)
    q2.set_ylabel("|cycle closure| / kcal mol$^{-1}$")
    q2.set_yscale("log")
    q2.set_title(f"B. Every cycle, both arms, and the permutation null\n"
                 f"n = {len(cpairs)} cycles; the bar is the median, not a mean",
                 fontsize=10)

    # --- improvement per cycle, with the replicate spread as error --------
    j = sorted(range(len(cpairs)), key=lambda i: imp[i])
    q3.axhline(0, color="0.7", lw=1.0)
    q3.errorbar(range(len(j)), [imp[i] for i in j],
                yerr=[spread[i] for i in j], fmt="o", ms=6, color=ON,
                ecolor="0.65", elinewidth=1.2, capsize=3, zorder=3,
                label="|off| $-$ |on|, error bar = within-arm replicate spread")
    q3.set_xlabel(f"cycle, ranked (n = {len(j)} independent cycles)")
    q3.set_ylabel("closure improvement / kcal mol$^{-1}$\n"
                  "positive means GCMC closes better")
    q3.set_title("C. Per-cycle improvement against the replicate spread\n"
                 "an error bar crossing zero is a cycle the seed could explain",
                 fontsize=10)
    q3.legend(fontsize=7.5, loc="upper left", framealpha=0.95)

    # --- observed against the uncertainty the run claims ------------------
    for arm, col in (("gcmc_off", OFF), ("gcmc_on", ON)):
        x = [num(r["expected_closure_kcal_mol"]) for r in cycles if r["arm"] == arm]
        y = [num(r["abs_closure_kcal_mol"]) for r in cycles if r["arm"] == arm]
        k = [i for i in range(len(x)) if x[i] and y[i]]
        q4.scatter([x[i] for i in k], [y[i] for i in k], s=34, c=col,
                   edgecolor="white", linewidth=0.5, zorder=3,
                   label=f"{arm}, n={len(k)} cycle-replicates")
    xl = q4.get_xlim()
    q4.plot(xl, xl, "k-", lw=1.0, zorder=1,
            label="observed = what MBAR predicts")
    for f in (10, 100):
        q4.plot(xl, [f * v for v in xl], "k:", lw=0.8, zorder=1)
        q4.annotate(f"{f}x", (xl[1], f * xl[1]), fontsize=7.5, color="0.4",
                    ha="right", va="bottom")
    q4.set_xscale("log")
    q4.set_yscale("log")
    q4.set_xlim(xl)
    q4.set_xlabel("expected closure, edge uncertainties in quadrature / kcal mol$^{-1}$")
    q4.set_ylabel("observed |closure| / kcal mol$^{-1}$")
    q4.set_title("D. Do the stated error bars mean anything?\n"
                 "one point per cycle and replicate", fontsize=10)
    q4.legend(fontsize=7.2, loc="upper left", framealpha=0.95)

    # QUOTED FROM WHAT IS DRAWN. Panel B plots one point per cycle, each the
    # mean over that arm's three replicates, so the caption quotes that median
    # and not the pooled median over every cycle-replicate, which is a different
    # number and would not match any bar on the figure.
    fig.suptitle("Cycle closure with Loch GCMC on and off, one shared basis\n"
                 + stamp_cl, fontsize=10.5, y=0.985)
    fig.text(0.5, 0.011,
             "Closure needs no experimental label, so it cannot be confounded by "
             "the reference data. The basis is built ONCE on the edges common to "
             "all six arm-replicates, so a cycle index is the same loop in every "
             f"arm.\nMedian |closure| over cycles, as drawn in B: off "
             f"{np.median(coff):.3f}, on {np.median(con):.3f}, permuted "
             f"{np.median(cperm):.3f} kcal/mol. Intervals resample CYCLES, "
             f"n = {len(cpairs)}.",
             ha="center", fontsize=7.2, color="0.35")
    fig.tight_layout(rect=(0, 0.028, 1, 0.948))
    fig.savefig(a.out_closure, dpi=170)
    plt.close(fig)
    say(f"wrote {a.out_closure}")

    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
