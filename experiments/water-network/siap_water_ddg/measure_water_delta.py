"""MEASURE only: how far is each WT water from the nearest A11N water?

The paper attributes a 1400-fold loss to an expelled water. This asks the
question the coordinates can answer: after superposing the mutant on the wild
type by CA atoms, does a wild-type water near residue 11 have no mutant
counterpart. It takes its structure pairs as an argument and reports every pair
rather than the most favourable one.

Panel A is the count either side, so a water that is genuinely gone shows as a
shorter bar. Panel B is the distribution of nearest-neighbour distances from
each WT water to the closest mutant water, which is the same question without a
threshold: a conserved network piles up near zero, an expelled water sits in the
right tail. The tolerance line is drawn, not assumed.
"""
from __future__ import annotations
import argparse, csv, sys
from pathlib import Path

import numpy as np
from pymol import cmd


def compare(wt_pdb, mut_pdb, resi, shell):
    cmd.reinitialize()
    cmd.load(wt_pdb, "wt"); cmd.load(mut_pdb, "mut")
    cmd.remove("not alt ''+A"); cmd.alter("all", "alt=''")
    rmsd = cmd.align("mut and name CA", "wt and name CA")[0]
    w = cmd.get_coords(f"wt and resn HOH and elem O within {shell} of (wt and resi {resi})")
    m = cmd.get_coords(f"mut and resn HOH and elem O within {shell} of (mut and resi {resi})")
    w = np.zeros((0, 3)) if w is None else np.asarray(w, float)
    m = np.zeros((0, 3)) if m is None else np.asarray(m, float)
    nn = (np.linalg.norm(w[:, None, :] - m[None, :, :], axis=2).min(axis=1)
          if len(w) and len(m) else np.full(len(w), np.inf))
    return rmsd, len(w), len(m), nn


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pairs", required=True); ap.add_argument("--pdb-dir", required=True)
    ap.add_argument("--mutation-resi", type=int, default=11)
    ap.add_argument("--shell", type=float, default=8.0)
    ap.add_argument("--out", required=True); ap.add_argument("--report")
    a = ap.parse_args()
    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    pairs = list(csv.DictReader(open(a.pairs), delimiter="\t"))
    D = Path(a.pdb_dir)
    rows = []
    for p in pairs:
        rmsd, nw, nm, nn = compare(str(D / f"{p['wt_pdb']}.pdb"),
                                   str(D / f"{p['mut_pdb']}.pdb"),
                                   a.mutation_resi, a.shell)
        for i, d in enumerate(nn):
            rows.append({"ligand": p["ligand"], "wt_pdb": p["wt_pdb"],
                         "mut_pdb": p["mut_pdb"], "ca_rmsd_A": round(rmsd, 3),
                         "n_wt_waters": nw, "n_mut_waters": nm, "water_index": i,
                         "nn_dist_A": round(float(d), 3), "shell_A": a.shell,
                         "note": p["note"]})
        say(f"  {p['ligand']:5s} {p['wt_pdb']}/{p['mut_pdb']}  CA RMSD {rmsd:.2f} A  "
            f"WT {nw:2d}  MUT {nm:2d}  median NN {np.median(nn):.2f} A")
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    say(f"wrote {a.out}: {len(rows)} WT waters over {len(pairs)} pairs")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__" or __name__ == "pymol":
    argv = sys.argv[1:]
    if "--" in argv:
        sys.argv = [sys.argv[0]] + argv[argv.index("--") + 1:]
    sys.exit(main())
