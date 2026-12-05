"""Where the route-to-route swing in the water term actually happens.

Four panels, points and never their mean, with the cohort and its size on the
figure because a figure travels away from its paragraph.

A. E_WL walked through the five conditions that separate the two causes, one
   line per structure and potential: the route's own selection, the same route
   restricted to the matched intersection, the intersection with the OTHER
   route's invented water hydrogens, the other route's intersection, and the
   other route's own selection. A swing that appears between the second and
   fourth points happened on identical heavy atoms.
B. The decisive scatter. Total swing against the part measured on matched atoms,
   with y = x drawn: points on the line mean geometry explains all of it, points
   on y = 0 mean set membership does. Set membership is plotted on the same axes.
C. The STANDARD control, the water count difference, against the total swing.
D. The invented water hydrogens' closest approach to the ligand against E_WL,
   which is the contact candidate B predicts and the crystal cannot constrain.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

STEPS = [("e_wl_route_a", "pdb2pqr\nown selection"),
         ("e_wl_iso_a", "pdb2pqr\nmatched"),
         ("__whB", "matched, pdbfixer\nwater hydrogens"),
         ("e_wl_iso_b", "pdbfixer\nmatched"),
         ("e_wl_route_b", "pdbfixer\nown selection")]
MARK = {"uma": "o", "mace_off": "s"}
COLOUR = {"SLB": "#1b5e9e", "NGE": "#c0392b", "KDN": "#2e7d32"}


def rows(path):
    with open(path, newline="") as fh:
        return [{k: v for k, v in r.items()} for r in csv.DictReader(fh)]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mechanism", required=True)
    ap.add_argument("--contacts", required=True)
    ap.add_argument("--random", required=True)
    ap.add_argument("--png", required=True)
    ap.add_argument("--report")
    a = ap.parse_args()

    lines: list[str] = []

    def say(s=""):
        print(s, flush=True); lines.append(s)

    m = rows(a.mechanism)
    for r in m:
        for k, v in list(r.items()):
            if k not in ("pdb", "method", "ligand", "res11"):
                r[k] = float(v)
        r["__whB"] = r["e_wl_iso_a"] + r["geo_waterH"]
    con = rows(a.contacts)
    rnd = rows(a.random)

    fig, ax = plt.subplots(2, 2, figsize=(13.5, 10.5))
    n_pdb = len({r["pdb"] for r in m})
    fig.suptitle(
        "SiaP water term: the preparation route's sign flip is measured on "
        "matched atoms\n"
        f"{n_pdb} deposited structures x 2 preparation routes x 2 potentials "
        f"= {len(m)} conditions; resampling unit = structure, n = {n_pdb}",
        fontsize=11.5)

    # --- A: the walk -------------------------------------------------------
    A = ax[0][0]
    xs = np.arange(len(STEPS))
    for r in m:
        ys = [r[k] for k, _ in STEPS]
        A.plot(xs, ys, "-", lw=1.0, alpha=0.45, color=COLOUR[r["ligand"]], zorder=1)
        A.plot(xs, ys, MARK[r["method"]], ms=5, color=COLOUR[r["ligand"]],
               mfc="none" if r["method"] == "mace_off" else COLOUR[r["ligand"]],
               zorder=2)
    A.axhline(0, color="0.6", lw=0.8)
    # Symmetric log, because one condition sits at -414 kcal/mol and the rest
    # within +/-110. A linear axis hides thirteen points behind the fourteenth
    # and dropping the outlier would be selecting on the dependent variable.
    A.set_yscale("symlog", linthresh=20)
    A.set_xticks(xs); A.set_xticklabels([lab for _, lab in STEPS], fontsize=7.5)
    A.set_ylabel("E_WL (kcal/mol), positive = repulsive")
    A.set_title("A. Where the swing happens. The two centre points share every "
                "heavy atom.", fontsize=9.5)
    A.axvspan(0.5, 3.5, color="0.92", zorder=0)
    hs = [plt.Line2D([], [], color=c, marker="o", ls="-", label=f"{k} ligand")
          for k, c in COLOUR.items()]
    hs += [plt.Line2D([], [], color="0.35", marker="o", ls="none", label="UMA"),
           plt.Line2D([], [], color="0.35", marker="s", ls="none", mfc="none",
                      label="MACE-OFF23")]
    A.legend(handles=hs, fontsize=7, loc="best", framealpha=0.9)

    # --- B: the decisive scatter ------------------------------------------
    B = ax[0][1]
    tot = np.array([r["swing_total"] for r in m])
    geo = np.array([r["swing_geometry"] for r in m])
    st = np.array([r["swing_set"] for r in m])
    lim = float(max(np.abs(np.concatenate([tot, geo, st]))) * 1.12) or 1.0
    B.plot([-lim, lim], [-lim, lim], "-", color="0.4", lw=1.0,
           label="y = x, geometry explains all of it")
    B.axhline(0, color="0.75", lw=0.8)
    for r, t, g, s in zip(m, tot, geo, st):
        B.plot(t, g, MARK[r["method"]], ms=7, color=COLOUR[r["ligand"]],
               mfc="none" if r["method"] == "mace_off" else COLOUR[r["ligand"]])
        B.plot(t, s, MARK[r["method"]], ms=5, color="0.55", alpha=0.7)
    B.plot([], [], "o", color="0.55", label="set membership, same x")
    B.set_xscale("symlog", linthresh=20); B.set_yscale("symlog", linthresh=20)
    B.set_xlim(-lim, lim); B.set_ylim(-lim, lim)
    B.set_xlabel("total swing, pdbfixer minus pdb2pqr (kcal/mol)")
    B.set_ylabel("component of the swing (kcal/mol)")
    B.set_title("B. Geometry on matched atoms against the whole swing", fontsize=9.5)
    B.legend(fontsize=7.5, loc="best")

    # --- C: the standard control ------------------------------------------
    C = ax[1][0]
    dn = np.array([r["d_n_waters"] for r in m])
    jitter = (np.arange(len(m)) % 3 - 1) * 0.06
    for r, x, y, j in zip(m, dn, tot, jitter):
        C.plot(x + j, y, MARK[r["method"]], ms=7, color=COLOUR[r["ligand"]],
               mfc="none" if r["method"] == "mace_off" else COLOUR[r["ligand"]])
    C.axhline(0, color="0.75", lw=0.8)
    C.axvline(0, color="0.75", lw=0.8, ls=":")
    C.set_yscale("symlog", linthresh=20)
    C.set_xlabel("water count difference, pdbfixer minus pdb2pqr")
    C.set_ylabel("total swing (kcal/mol)")
    C.set_title("C. STANDARD control. Conditions at x = 0 have identical counts "
                "either side.", fontsize=9.5)

    # --- D: the invented contact ------------------------------------------
    D = ax[1][1]
    e_by = {}
    for r in m:
        e_by[(r["pdb"], "pdb2pqr")] = r["e_wl_route_a"]
        e_by[(r["pdb"], "pdbfixer")] = r["e_wl_route_b"]
    for c in con:
        for meth in sorted(MARK):
            k = (c["pdb"], c["protonation"])
            hits = [r for r in m if r["pdb"] == c["pdb"] and r["method"] == meth]
            if not hits:
                continue
            y = (hits[0]["e_wl_route_a"] if c["protonation"] == "pdb2pqr"
                 else hits[0]["e_wl_route_b"])
            D.plot(float(c["min_wH_ligany_A"]), y, MARK[meth], ms=7,
                   color=COLOUR[{"6H76": "SLB", "6H75": "SLB", "2XA5": "SLB",
                                 "2WYK": "NGE", "2WX9": "NGE",
                                 "2V4C": "KDN", "2WYP": "KDN"}[c["pdb"]]],
                   mfc="none" if c["protonation"] == "pdbfixer" else None,
                   alpha=0.9)
    D.axhline(0, color="0.75", lw=0.8)
    D.set_yscale("symlog", linthresh=20)
    D.set_xlabel("closest approach of an INVENTED water hydrogen to the ligand (A)")
    D.set_ylabel("E_WL for that route (kcal/mol)")
    D.set_title("D. The contact no deposition constrains. Open = pdbfixer, "
                "filled = pdb2pqr.", fontsize=9.5)

    out = [r for r in m if abs(r["swing_total"]) > 200]
    for r in out:
        A.annotate(f"{r['pdb']} {r['method']}\nMACE-OFF23 alone, see the report",
                   xy=(0, r["e_wl_route_a"]), xytext=(0.15, r["e_wl_route_a"] * 0.55),
                   fontsize=7, color="0.25",
                   arrowprops=dict(arrowstyle="-", color="0.5", lw=0.7))
    say(f"conditions beyond +/-200 kcal/mol, annotated rather than dropped: "
        + (", ".join(f"{r['pdb']}/{r['method']}" for r in out) or "none"))

    fig.tight_layout(rect=(0, 0, 1, 0.945))
    fig.savefig(a.png, dpi=150)
    say(f"wrote {a.png}: {len(m)} conditions, {n_pdb} structures, "
        f"{len(rnd)} random-control rows")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
