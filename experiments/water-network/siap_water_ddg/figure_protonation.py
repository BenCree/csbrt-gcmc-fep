"""Where do PDBFixer and PDB2PQR/PROPKA disagree, across the whole cohort?

PDBFixer runs NO pKa calculation; OpenMM's `addHydrogens` picks a histidine
tautomer from local hydrogen bonding geometry instead. PDB2PQR with PROPKA
predicts titration states from computed pKa values at the requested pH. Both
therefore choose, by different criteria, and an earlier version of this file said
PDBFixer never chooses, which the data refutes: it returns 7 HIE of 37.

Panel A: hydrogens per structure under each route, which is where a titratable
group protonated by one and not the other would show.
Panel B: histidine tautomers, HID with the hydrogen on ND1 against HIE with it
on NE2. A flip swaps a donor for an acceptor at that ring nitrogen, which is
what a hydrogen-bond network is built from.
Panel C: how far each disagreeing residue sits from the ligand, because a
tautomer that is real and 13 A away changes nothing that gets scored.
"""
from __future__ import annotations
import argparse, csv, glob, sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tables", nargs="+", required=True)
    ap.add_argument("--distances", help="optional CSV: pdb,chain,resi,d_to_ligand_A")
    ap.add_argument("--png", required=True); ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    rows = []
    for f in a.tables:
        rows += list(csv.DictReader(open(f)))
    pdbs = sorted({r["pdb"] for r in rows})
    say(f"{len(rows)} residue rows over {len(pdbs)} structures")

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2))

    ax = axes[0]
    hf = [sum(int(r["n_h_pdbfixer"]) for r in rows if r["pdb"] == p) for p in pdbs]
    hq = [sum(int(r["n_h_pdb2pqr"]) for r in rows if r["pdb"] == p) for p in pdbs]
    x = np.arange(len(pdbs))
    ax.bar(x - 0.2, hf, 0.38, label="PDBFixer", color="#4a7fb5")
    ax.bar(x + 0.2, hq, 0.38, label="PDB2PQR / PROPKA", color="#c0504d")
    for i, (f, q) in enumerate(zip(hf, hq)):
        ax.text(i, max(f, q) * 1.01, f"$\\Delta$ {q - f:+d}", ha="center", fontsize=9)
    ax.set_xticks(x); ax.set_xticklabels(pdbs, rotation=45, ha="right")
    ax.set_ylabel("hydrogens placed"); ax.set_ylim(0, max(hf + hq) * 1.12)
    ax.set_title("A. total hydrogens per structure\nidentical counts mean no titration "
                 "state differs")
    ax.legend(fontsize=8)

    ax = axes[1]
    his = [r for r in rows if r["his_pdb2pqr"]]
    states = ["HID (ND1)", "HIE (NE2)", "HIP (both, +1)"]
    fcount = Counter(r["his_pdbfixer"] for r in his)
    qcount = Counter(r["his_pdb2pqr"] for r in his)
    xs = np.arange(len(states))
    ax.bar(xs - 0.2, [fcount.get(s, 0) for s in states], 0.38, label="PDBFixer",
           color="#4a7fb5")
    ax.bar(xs + 0.2, [qcount.get(s, 0) for s in states], 0.38, label="PDB2PQR / PROPKA",
           color="#c0504d")
    ax.set_xticks(xs); ax.set_xticklabels(states, fontsize=9)
    ax.set_ylabel(f"histidines (n = {len(his)} over {len(pdbs)} structures)")
    flips = sum(1 for r in his if r["his_pdbfixer"] != r["his_pdb2pqr"])
    ax.set_title(f"B. histidine tautomer assignment\n{flips} of {len(his)} disagree "
                 f"({100*flips/len(his):.0f}%); both routes choose, by different criteria")
    ax.legend(fontsize=8)

    ax = axes[2]
    dist = {}
    if a.distances and Path(a.distances).exists():
        for r in csv.DictReader(open(a.distances)):
            dist[(r["pdb"], r["chain"], r["resi"])] = float(r["d_to_ligand_A"])
    flipped = [r for r in his if r["his_pdbfixer"] != r["his_pdb2pqr"]]
    if dist and flipped:
        d = [dist.get((r["pdb"], r["chain"], r["resi"]), np.nan) for r in flipped]
        lab = [f"{r['pdb']} {r['chain']}:{r['resi']}" for r in flipped]
        ax.barh(np.arange(len(d)), d, color="#c0504d")
        ax.axvline(6.0, color="k", ls="--", lw=1.2)
        ax.text(6.1, len(d) * 0.5, "6 $\\AA$ pocket cutoff", rotation=90, fontsize=8,
                va="center")
        ax.set_yticks(np.arange(len(d))); ax.set_yticklabels(lab, fontsize=8)
        ax.set_xlabel("distance from the flipped histidine to the ligand / $\\AA$")
        ax.set_title("C. does the disagreement reach the pocket?\nbars right of the line "
                     "do not")
    else:
        by = defaultdict(int)
        for r in flipped:
            by[r["pdb"]] += 1
        ax.bar(range(len(pdbs)), [by.get(p, 0) for p in pdbs], color="#c0504d")
        ax.set_xticks(range(len(pdbs))); ax.set_xticklabels(pdbs, rotation=45, ha="right")
        ax.set_ylabel("histidines whose tautomer differs")
        ax.set_title("C. tautomer disagreements per structure")

    fig.suptitle("SiaP, Darby 2019: two protonation routes on the same seven crystal "
                 "structures at pH 7. PDBFixer runs no pKa calculation; PROPKA does.",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(a.png, dpi=150)

    diff_h = sum(1 for r in rows if r["n_h_pdbfixer"] != r["n_h_pdb2pqr"])
    say(f"  residues differing in hydrogen count: {diff_h} of {len(rows)}")
    say(f"  histidines: {len(his)}, tautomer disagreements: {flips}")
    say(f"  PDBFixer: {dict(fcount)}")
    say(f"  PDB2PQR : {dict(qcount)}")
    say(f"wrote {a.png}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
