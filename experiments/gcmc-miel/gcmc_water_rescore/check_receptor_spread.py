"""How different are 492 crystal structures of one protein, really?

WHY THIS DECIDES A CAMPAIGN. A GCMC water map is computed per receptor, so 492
receptors costs 492 runs. If those receptors are the same protein to within
crystallographic noise, the maps are 492 measurements of one pocket and the
campaign is paying 492 times for one answer. The question is not rhetorical:
these are fragment-screening structures of one protein, so the differences are
whatever a bound fragment and a different crystal do to the backbone and the
side chains.

WHAT IS MEASURED. Backbone RMSD between receptor pairs after a Kabsch fit on
the shared residues, and separately the RMSD of the POCKET side chains, which
is what a water network actually sees. A backbone that agrees to 0.2 A can still
carry a rotamer flip that opens or closes a hydration site, so reporting only
the backbone would answer an easier question than the one being asked.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import pathlib
import sys
import warnings

import numpy as np


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--sample", type=int, default=40)
    parser.add_argument("--pocket-radius", type=float, default=8.0)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    import MDAnalysis as mda

    rng = np.random.default_rng(args.seed)
    rows = list(csv.DictReader(open(args.cohort)))
    picked = [rows[i] for i in rng.choice(len(rows), min(args.sample, len(rows)),
                                          replace=False)]

    loaded = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for row in picked:
            path = pathlib.Path(row["receptor_pdb"])
            if not path.exists():
                continue
            universe = mda.Universe(str(path))
            alpha = universe.select_atoms("protein and name CA")
            resids = alpha.resids
            loaded.append((row["receptor"], universe, alpha, set(resids.tolist())))

    if len(loaded) < 2:
        print(f"FAIL: only {len(loaded)} structures readable")
        return 1

    shared = set.intersection(*[s for _, _, _, s in loaded])
    print(f"{len(loaded)} structures sampled, {len(shared)} C-alpha shared by all")

    # The pocket is defined once, from the first structure's ligand, so every
    # pair is compared on the same residues rather than on its own pocket.
    reference_name, reference_universe, _, _ = loaded[0]
    ligand = reference_universe.select_atoms("not protein and not resname HOH WAT")
    if ligand.n_atoms:
        centre = ligand.positions.mean(0)
    else:
        centre = reference_universe.select_atoms("protein").positions.mean(0)
    reference_alpha = reference_universe.select_atoms("protein and name CA")
    near = {int(r) for r, p in zip(reference_alpha.resids, reference_alpha.positions)
            if np.linalg.norm(p - centre) <= args.pocket_radius + 6.0}
    pocket = sorted(shared & near)
    print(f"  pocket: {len(pocket)} residues within "
          f"{args.pocket_radius + 6.0:.0f} A of the reference ligand centre")

    def coordinates(universe, resids, selection):
        atoms = universe.select_atoms(
            f"protein and ({selection}) and resid {' '.join(map(str, resids))}")
        order = np.lexsort((atoms.names, atoms.resids))
        return atoms.positions[order], atoms.resids[order], atoms.names[order]

    def rmsd(a, b):
        a = a - a.mean(0); b = b - b.mean(0)
        u, _, vt = np.linalg.svd(a.T @ b)
        d = np.sign(np.linalg.det(u @ vt))
        rotation = u @ np.diag([1.0, 1.0, d]) @ vt
        return float(np.sqrt(((a @ rotation - b) ** 2).sum(-1).mean()))

    results = {"backbone (all shared CA)": [], "pocket CA": [],
               "pocket side chains": []}
    ordered = sorted(shared)
    for (name_a, ua, _, _), (name_b, ub, _, _) in itertools.combinations(loaded, 2):
        for label, resids, selection in (
                ("backbone (all shared CA)", ordered, "name CA"),
                ("pocket CA", pocket, "name CA"),
                ("pocket side chains", pocket,
                 "not name N CA C O and not name H*")):
            xa, ra, na = coordinates(ua, resids, selection)
            xb, rb, nb = coordinates(ub, resids, selection)
            if len(xa) != len(xb) or not np.array_equal(na, nb):
                # Different atom sets, usually an altloc or a missing side chain.
                # Skipped rather than force-matched: a pairing by index would
                # compare a CB to a CG and report a large difference that is an
                # artefact of the join.
                continue
            results[label].append(rmsd(xa, xb))

    print(f"\n{'quantity':<26}{'pairs':>7}{'median':>9}{'p90':>8}{'max':>8}")
    for label, values in results.items():
        if not values:
            print(f"{label:<26}{'0':>7}   no comparable pairs")
            continue
        v = np.array(values)
        print(f"{label:<26}{len(v):>7}{np.median(v):>9.3f}{np.percentile(v, 90):>8.3f}"
              f"{v.max():>8.3f}")
    print("\nAll values in angstrom, between pairs of DIFFERENT crystal structures "
          "of the same protein.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
