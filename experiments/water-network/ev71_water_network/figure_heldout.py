"""The held-out result as four scatter panels, drawn by the rule that computes it.

WHAT ONE POINT IS, PANEL BY PANEL. This is decided before the figure is drawn,
because an experiment whose result cannot be drawn as arm against baseline has
not decided what it is comparing.

  A  one (ligand, site): the single-frame MLP interaction energy of that site's
     water against how long the same molecule stays there, over 31 held-out
     ligands. Residence is on a log axis because 26 of 33 sites sit at 1 to 5
     frames and two sit near 500 and 700; on a linear axis the panel would be a
     flat line and two dots and would hide the thing the reader has to judge.
  B  the same rows, ranked WITHIN ligand, with the energy and the burial count
     as two series on ONE pair of axes. Ranks rather than kcal/mol because a
     count of atoms and an energy cannot share an x axis otherwise, and putting
     the baseline in a separate panel is how a reader stops comparing them.
  C  one LIGAND: its own rank correlation, for the method and for the standard,
     with the pooled estimate and its cluster-bootstrap interval drawn as an
     error bar and the random control's envelope as a band. Points, never a bar
     of their mean.
  D  one (ligand, site) again, but as within-ligand rank residuals after burial
     is removed, which is the partial that decides whether the MLP adds anything
     a counting rule could not. The random control carried through the same
     residual construction is drawn underneath in grey.

THE FIGURE NAMES ITS DATASET AND ITS SIZE. Rows and independent units differ here
by about thirty times, so both are in the suptitle beside the resampling unit. A
figure travels away from its paragraph, and this project has been caught three
times exactly that way.

A FALSIFIED PREDICTION GETS THE SAME FIGURE A CONFIRMED ONE WOULD. Nothing below
branches on the sign of the result.
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import OrderedDict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from stats_heldout import cluster_bootstrap_ci, ranks, spearman  # noqa: E402

METHOD, STANDARD, RANDOM = "#1b4a8a", "#c2691a", "#9aa0a6"


def load(path):
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        for k, v in list(r.items()):
            if k in ("ligand", "site_id", "sd_e_int_kcal"):
                continue
            try:
                r[k] = float(v)
            except (TypeError, ValueError):
                pass
    return rows


def within_ligand_ranks(rows, col):
    idx = OrderedDict()
    for i, r in enumerate(rows):
        idx.setdefault(r["ligand"], []).append(i)
    out = [0.0] * len(rows)
    for _, ii in idx.items():
        rv = ranks([rows[i][col] for i in ii])
        # normalised to [0, 1] so ligands with different numbers of scored sites
        # sit on one axis instead of the wider ones dominating it
        n = len(ii)
        for i, v in zip(ii, rv):
            out[i] = (v - 1) / (n - 1) if n > 1 else 0.5
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--heldout", required=True)
    ap.add_argument("--per-ligand", required=True)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--persistent", nargs="+", default=["HS009", "HS004"])
    ap.add_argument("--png", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()
    lines = []

    def say(s):
        print(s, flush=True)
        lines.append(s)

    rows = load(a.heldout)
    per_lig = load(a.per_ligand)
    summary = {r["claim"]: r for r in csv.DictReader(open(a.summary))}
    ligs = sorted({r["ligand"] for r in rows})
    E = np.array([r["mean_e_int_kcal"] for r in rows])
    R = np.array([r["median_residence_frames"] for r in rows])
    B = np.array([r["burial_5A"] for r in rows])
    G = [r["ligand"] for r in rows]
    pers = np.array([bool(r["is_persistent_site"]) for r in rows])

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.6))
    ax = axes[0, 0]

    # -------------------------------------------------------------- panel A
    jitter = np.random.default_rng(11).normal(0, 0.035, len(R))
    Rj = np.clip(R, 0.9, None) * np.exp(jitter)
    ax.scatter(E[~pers], Rj[~pers], s=17, c=METHOD, alpha=0.40, lw=0,
               label=f"ordinary sites ({int((~pers).sum())})")
    marks = ["D", "^"]
    for m, sid in zip(marks, a.persistent):
        k = np.array([r["site_id"] == sid for r in rows])
        if k.any():
            ax.scatter(E[k], Rj[k], s=64, marker=m, facecolor="none",
                       edgecolor="#b5122b", lw=1.6,
                       label=f"{sid}, one trapped water ({int(k.sum())})")
    ax.set_yscale("log")
    ax.set_xlabel("single-frame MLP interaction energy of the site water "
                  "(kcal/mol)\nmore negative is more strongly bound")
    ax.set_ylabel("median residence of one molecule\n"
                  "(frames, log, jittered; frames are not a time)")
    s1 = summary.get("P1_energy_tracks_residence_heldout", {})
    ax.set_title(f"A. energy against residence, one point per (ligand, site)\n"
                 f"rho = {float(s1.get('rho', 'nan')):+.3f}, 95% CI "
                 f"[{float(s1.get('ci_lo', 'nan')):+.3f}, "
                 f"{float(s1.get('ci_hi', 'nan')):+.3f}] over "
                 f"{s1.get('n_ligands', '?')} ligands, "
                 f"p = {float(s1.get('p_permutation_within_ligand', 'nan')):.4f}",
                 fontsize=10)
    ax.legend(fontsize=7.5, loc="upper left", framealpha=0.9)
    ax.grid(alpha=0.25, lw=0.5)

    # -------------------------------------------------------------- panel B
    ax = axes[0, 1]
    re_ = np.array(within_ligand_ranks(rows, "mean_e_int_kcal"))
    rb_ = np.array(within_ligand_ranks(rows, "burial_5A"))
    rr_ = np.array(within_ligand_ranks(rows, "median_residence_frames"))
    jx = np.random.default_rng(12).normal(0, 0.012, len(rr_))
    ax.scatter(re_ + jx, rr_ + jx, s=15, c=METHOD, alpha=0.40, lw=0,
               label=f"MLP energy (method), rho = {spearman(list(re_), list(rr_)):+.3f}")
    ax.scatter(rb_ + jx, rr_ + jx, s=15, c=STANDARD, alpha=0.40, lw=0,
               marker="s",
               label=f"burial within 5.0 A (STANDARD), "
                     f"rho = {spearman(list(rb_), list(rr_)):+.3f}")
    ax.set_xlabel("within-ligand rank of the predictor, normalised to [0, 1]\n"
                  "energy ascending, so 0 is the most negative energy and the "
                  "least buried water")
    ax.set_ylabel("within-ligand rank of median residence")
    ax.set_title("B. the method and the counting rule on ONE pair of axes\n"
                 "ranks are within ligand, so each ligand's offset is removed",
                 fontsize=10)
    ax.legend(fontsize=7.5, loc="upper left", framealpha=0.9)
    ax.grid(alpha=0.25, lw=0.5)

    # -------------------------------------------------------------- panel C
    ax = axes[1, 0]
    # BOTH arms must be defined for a ligand to appear, so the method and the
    # standard are drawn on the same ligands. Plotting each on whichever ligands
    # it happened to resolve would be the pooling this experiment exists to avoid.
    rows_ok = [r for r in per_lig
               if r["rho_energy_residence"] != "" and r["rho_burial_residence"] != ""]
    ye = np.array([float(r["rho_energy_residence"]) for r in rows_ok])
    yb = np.array([float(r["rho_burial_residence"]) for r in rows_ok])
    yp = np.array([float(r["rho_permuted_residence"]) for r in rows_ok
                   if r["rho_permuted_residence"] != ""])
    jx = np.random.default_rng(13).normal(0, 0.055, len(ye))
    if len(yp) > 2:
        lo_p, hi_p = np.percentile(yp, [2.5, 97.5])
        ax.axhspan(lo_p, hi_p, color=RANDOM, alpha=0.22, zorder=0,
                   label=f"RANDOM control, central 95% of {len(yp)} per-ligand rho")
    ax.axhline(0, color="k", lw=0.8, zorder=1)
    ax.scatter(np.zeros(len(ye)) + jx, ye, s=30, c=METHOD, alpha=0.75, lw=0,
               zorder=3, label="MLP energy, one point per ligand")
    ax.scatter(np.ones(len(yb)) + jx, yb, s=30, c=STANDARD, alpha=0.75, lw=0,
               marker="s", zorder=3, label="burial (STANDARD), one point per ligand")
    for j, (key, col) in enumerate((("P1_energy_tracks_residence_heldout", METHOD),
                                    ("P5_burial_standard_heldout", STANDARD))):
        s = summary.get(key)
        if not s:
            continue
        r_, l_, h_ = (float(s["rho"]), float(s["ci_lo"]), float(s["ci_hi"]))
        ax.errorbar([j], [r_], yerr=[[r_ - l_], [h_ - r_]], fmt="o", ms=9,
                    color="k", mfc=col, mec="k", capsize=6, lw=1.8, zorder=5)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["MLP interaction energy", "burial within 5.0 A"])
    ax.set_ylabel("Spearman rho against median residence\n"
                  "black marker: pooled, bars 95% CI over LIGANDS")
    ax.set_title("C. every ligand's own rho, and the pooled interval\n"
                 f"points are the {len(ye)} ligands with at least 8 scored "
                 f"sites, not their mean", fontsize=10)
    ax.legend(fontsize=7.5, loc="lower left", framealpha=0.9)
    ax.grid(alpha=0.25, lw=0.5, axis="y")

    # -------------------------------------------------------------- panel D
    ax = axes[1, 1]
    xr = np.array([r["rank_resid_energy_given_burial"] for r in rows])
    yr = np.array([r["rank_resid_residence_given_burial"] for r in rows])
    pr = np.array([r["rank_resid_permuted_given_burial"] for r in rows])
    ax.axhline(0, color="k", lw=0.6)
    ax.axvline(0, color="k", lw=0.6)
    ax.scatter(pr, yr, s=14, c=RANDOM, alpha=0.35, lw=0,
               label="RANDOM control through the same residuals")
    ax.scatter(xr, yr, s=16, c=METHOD, alpha=0.50, lw=0, label="MLP energy")
    s6 = summary.get("P6_energy_beyond_burial_heldout", {})
    s4b = summary.get("P4b_random_control_beyond_burial", {})
    if xr.size > 2:
        b = np.polyfit(xr, yr, 1)
        xx = np.linspace(xr.min(), xr.max(), 20)
        ax.plot(xx, np.polyval(b, xx), color=METHOD, lw=1.6)
    ax.set_xlabel("within-ligand rank of the predictor, less its fit on "
                  "rank(burial)")
    ax.set_ylabel("within-ligand rank of residence, less its fit on "
                  "rank(burial)")
    ax.set_title(f"D. the partial: what survives removing burial\n"
                 f"energy rho = {float(s6.get('rho', 'nan')):+.3f} "
                 f"[{float(s6.get('ci_lo', 'nan')):+.3f}, "
                 f"{float(s6.get('ci_hi', 'nan')):+.3f}], "
                 f"random {float(s4b.get('rho', 'nan')):+.3f} "
                 f"[{float(s4b.get('ci_lo', 'nan')):+.3f}, "
                 f"{float(s4b.get('ci_hi', 'nan')):+.3f}], over "
                 f"{s6.get('n_ligands', '?')} ligands", fontsize=10)
    ax.legend(fontsize=7.5, loc="upper right", framealpha=0.9)
    ax.grid(alpha=0.25, lw=0.5)

    fig.suptitle(
        f"EV71 2A GCMC hydration sites: does a single-frame MLP energy find "
        f"kinetically trapped water?\n"
        f"{len(rows)} (ligand, site) rows over {len(ligs)} HELD-OUT ligands and "
        f"{len({r['site_id'] for r in rows})} sites, 6 replicates each, 2500 "
        f"frames; resampling unit = ligand\n"
        f"x6738a excluded: it is the one ligand the claim was written on. "
        f"Prediction registered at rho = -0.613 before these energies existed.",
        fontsize=11.5)
    fig.tight_layout(rect=(0, 0, 1, 0.925))
    fig.savefig(a.png, dpi=170)
    say(f"wrote {a.png}: {len(rows)} rows, {len(ligs)} ligands, "
        f"{len({r['site_id'] for r in rows})} sites")
    say(f"  panel C shows {len(ye)} ligands with a defined rho, "
        f"{len(per_lig) - len(rows_ok)} unverifiable")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
