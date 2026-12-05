"""A water network with real geometry: GCMC occupancy, but molecules from the run.

THE PROBLEM THIS SOLVES. `sites.csv` gives a hydration site as an oxygen
position and an occupancy, which is what 500 production samples support. It has
no hydrogens. A machine-learned potential scoring a bare oxygen is not scoring
water, and placing hydrogens in an idealised geometry with a guessed orientation
would put a modelling choice at the centre of the comparison: water orientation
sets the sign and size of a hydrogen bond, so the A/B would measure the guess.

WHAT IS DONE INSTEAD. `waters_final.pdb` holds the real waters inside the
sphere at the end of production, hydrogens included, in the receptor's own
frame. Each site above the occupancy threshold is matched to the water molecule
nearest it there and that molecule is taken whole: the occupancy decides WHICH
sites are in the network, the simulation decides what each water looks like.

NOT `ghosts.pdb`, WHICH IS THE OBVIOUS FILE AND THE WRONG ONE. That file is
written BEFORE the run, with the sphere's waters converted to ghosts, so the
sphere is empty in it. Measured on 2OBF: zero water oxygens inside the 8 A
sphere where production averaged 13.1. An earlier version of this script read
it and matched almost nothing, which the quarantine reported rather than
silently placing waters at whatever bulk solvent happened to be nearest.

WHAT THIS COSTS, STATED RATHER THAN HIDDEN. The geometry is one frame, the last
one, while the occupancy is an average over the production run. So a site that
is 60 percent occupied contributes a molecule that happened to be there at the
end, and a site that is genuinely occupied but empty in that final frame is
dropped and recorded. The alternative, averaging coordinates over frames,
produces a water at the mean of two rotamers, which is a geometry that never
occurred.

DISPLACED WATERS MUST BE REMOVED, AND COUNTING THEM IS A RESULT.

The GCMC is run APO, so water fills the whole pocket including the volume the
ligand occupies. Measured before this was handled: water oxygens sat 0.143 to
0.99 angstrom from ligand heavy atoms, and handing that to a machine-learned
potential returned interaction energies up to 2.2e11 kcal/mol. Those waters are
the ones a ligand DISPLACES on binding; they cannot be present at the same time
as it, and the number of them is a physical quantity in its own right, not
bookkeeping.

So a water whose oxygen lies within `--displace-distance` of any ligand heavy
atom is removed and counted. The count is written per system and per threshold
as `n_displaced`, and what remains is the network a bound ligand actually sees.

AND SO MUST WATERS THAT CLASH WITH THE SCORING RECEPTOR. The GCMC runs on a
whole solvated receptor; the scoring runs on a truncated active-site model with
capping hydrogens that do not exist in the whole one. A water can therefore sit
exactly where a cap was later placed. Measured on 2XB8: a water oxygen 0.535
angstrom from a receptor hydrogen, which put -663.95 kcal/mol into an
interaction energy whose other systems sat between -9 and +37. These are
removed and counted separately from the ligand-displaced ones, because they are
an artefact of comparing two preparations and not a fact about binding.

THE LADDER OF THRESHOLDS IS THE POINT. A network is not one object: it is
whatever you get for a given occupancy cut. Emitting several makes the A/B a
curve rather than a single arm, so "water helps" can be distinguished from "one
particular cut helps", and a monotone trend is evidence where a single point
is not.
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys

import numpy as np


def read_pdb_waters(path):
    """Every water molecule in a PDB, grouped by residue, hydrogens included."""
    molecules = {}
    for line in pathlib.Path(path).read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() not in ("HOH", "WAT", "SOL"):
            continue
        key = (line[21], line[22:27])
        element = (line[76:78].strip() or line[12:16].strip()[0]).capitalize()
        molecules.setdefault(key, []).append(
            (element, float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return molecules


def ligand_coordinates(path, title):
    """Heavy-atom coordinates of one record of a multi-record SDF."""
    for block in pathlib.Path(path).read_text().split("$$$$"):
        lines = block.lstrip("\n").splitlines()
        if not lines or lines[0].strip() != title:
            continue
        count = int(lines[3][:3])
        out = []
        for index in range(count):
            row = lines[4 + index]
            if row[31:34].strip().upper() != "H":
                out.append([float(row[:10]), float(row[10:20]), float(row[20:30])])
        return np.array(out) if out else None
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gcmc-root", required=True,
                        help="directory of <system>/{sites.csv,waters_final.pdb}")
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--occupancies", type=float, nargs="+",
                        default=[0.9, 0.7, 0.5, 0.3])
    parser.add_argument("--ligands", default="",
                        help="multi-record SDF keyed by system title. Waters "
                             "overlapping the ligand are removed and counted; "
                             "without this they are kept, which is only correct "
                             "for an apo comparison.")
    parser.add_argument("--receptors", default="",
                        help="directory of <system>.pdb scoring receptors. A "
                             "water clashing with one is removed and counted, "
                             "since it cannot be scored against a receptor it "
                             "overlaps.")
    parser.add_argument("--clash-distance", type=float, default=1.8,
                        help="angstrom from any scoring-receptor atom within "
                             "which a water oxygen is taken as clashing")
    parser.add_argument("--displace-distance", type=float, default=2.4,
                        help="angstrom from a ligand heavy atom within which a "
                             "water oxygen is taken as displaced. 2.4 sits below "
                             "a hydrogen bond at 2.8 and above a clash.")
    parser.add_argument("--match-distance", type=float, default=1.5,
                        help="angstrom from a site centre to accept a water as it")
    args = parser.parse_args()

    root = pathlib.Path(args.gcmc_root)
    out = pathlib.Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rows, quarantine = [], []

    for directory in sorted(d for d in root.iterdir() if d.is_dir()):
        system = directory.name
        sites_path = directory / "sites.csv"
        ghosts_path = directory / "waters_final.pdb"
        if not sites_path.exists() or not ghosts_path.exists():
            quarantine.append(f"{system}: missing "
                              f"{'sites.csv' if not sites_path.exists() else 'waters_final.pdb'}")
            continue
        with sites_path.open() as handle:
            sites = list(csv.DictReader(handle))
        if not sites:
            quarantine.append(f"{system}: sites.csv has no rows")
            continue
        receptor = None
        if args.receptors:
            candidate = pathlib.Path(args.receptors) / f"{system}.pdb"
            if candidate.exists():
                receptor = np.array(
                    [[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                     for l in candidate.read_text().splitlines()
                     if l.startswith(("ATOM", "HETATM"))])
        ligand = (ligand_coordinates(args.ligands, system) if args.ligands
                  else None)
        if args.ligands and ligand is None:
            quarantine.append(f"{system}: no record titled {system} in "
                              f"{args.ligands}, so displaced waters cannot be "
                              f"removed and this system is skipped")
            continue
        molecules = read_pdb_waters(ghosts_path)
        if not molecules:
            quarantine.append(f"{system}: no waters in waters_final.pdb")
            continue

        keys = list(molecules)
        oxygens = np.array([[a[1], a[2], a[3]] for key in keys
                            for a in molecules[key] if a[0] == "O"])
        oxygen_keys = [key for key in keys
                       for a in molecules[key] if a[0] == "O"]

        for threshold in args.occupancies:
            chosen, unmatched, used = [], 0, set()
            for site in sorted(sites, key=lambda s: -float(s["occupancy"])):
                if float(site["occupancy"]) < threshold:
                    continue
                centre = np.array([float(site["x"]), float(site["y"]),
                                   float(site["z"])])
                distance = np.linalg.norm(oxygens - centre, axis=1)
                order = np.argsort(distance)
                placed = False
                for index in order[:5]:
                    if distance[index] > args.match_distance:
                        break
                    key = oxygen_keys[index]
                    if key in used:          # one molecule cannot serve two sites
                        continue
                    used.add(key)
                    chosen.append((site["site_id"], molecules[key]))
                    placed = True
                    break
                if not placed:
                    unmatched += 1

            displaced, clashing = 0, 0
            if receptor is not None:
                kept = []
                for site_id, atoms in chosen:
                    oxygen = next((np.array(a[1:]) for a in atoms if a[0] == "O"),
                                  None)
                    if oxygen is not None and np.linalg.norm(
                            receptor - oxygen, axis=1).min() < args.clash_distance:
                        clashing += 1
                        continue
                    kept.append((site_id, atoms))
                chosen = kept
            if ligand is not None:
                kept = []
                for site_id, atoms in chosen:
                    oxygen = next((np.array(a[1:]) for a in atoms if a[0] == "O"),
                                  None)
                    if oxygen is not None and np.linalg.norm(
                            ligand - oxygen, axis=1).min() < args.displace_distance:
                        displaced += 1
                        continue
                    kept.append((site_id, atoms))
                chosen = kept

            destination = out / f"{system}_occ{int(100 * threshold):03d}.pdb"
            # The B-factor column carries the site's GCMC occupancy (0 to 1), so
            # a viewer colouring by B shows how often the pocket held water
            # there. Ben, 2026-09-26: "the beta factors should represent
            # occupancy". It was 0.00 for every water before this.
            occupancy_of = {s["site_id"]: float(s["occupancy"]) for s in sites}
            lines, serial = [], 1
            for resseq, (site_id, atoms) in enumerate(chosen, start=1):
                for element, x, y, z in atoms:
                    # PDB columns: 13-16 atom name, 17 altLoc, 18-20 residue
                    # name, 22 chain, 23-26 sequence. Omitting altLoc shifts the
                    # residue name one column early so it reads "OH " and every
                    # reader that selects water by name silently matches
                    # nothing. That happened, in three separate copies of this
                    # line.
                    lines.append(
                        "HETATM{:5d} {:<4}{:1}{:>3} {:1}{:4d}{:1}   "
                        "{:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}          {:>2}".format(
                            serial % 100000, f" {element}", " ", "HOH", "W",
                            resseq, " ", x, y, z, 1.00, occupancy_of[site_id],
                            element))
                    serial += 1
            lines.append("END")
            destination.write_text("\n".join(lines) + "\n")

            rows.append({
                "system": system, "occupancy_threshold": threshold,
                "n_sites_above": sum(1 for s in sites
                                     if float(s["occupancy"]) >= threshold),
                "n_waters_placed": len(chosen),
                "n_unmatched": unmatched,
                "n_displaced": displaced,
                "n_clashing_receptor": clashing,
                "n_atoms": serial - 1,
                "pdb": str(destination),
            })
            if unmatched:
                quarantine.append(
                    f"{system} at occupancy {threshold}: {unmatched} of "
                    f"{rows[-1]['n_sites_above']} sites had no water within "
                    f"{args.match_distance} A in the final frame, so they are "
                    f"absent from the network")

    table = out.parent / "water_networks.csv"
    if rows:
        with table.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

    lines = [f"{len({r['system'] for r in rows})} systems, {len(rows)} networks, "
             f"{len(quarantine)} notes"]
    for threshold in args.occupancies:
        block = [r for r in rows if r["occupancy_threshold"] == threshold]
        if block:
            lines.append(
                f"  occupancy >= {threshold}: median "
                f"{np.median([r['n_waters_placed'] for r in block]):.0f} waters "
                f"placed of {np.median([r['n_sites_above'] for r in block]):.0f} "
                f"sites, range {min(r['n_waters_placed'] for r in block)} to "
                f"{max(r['n_waters_placed'] for r in block)}")
    lines += [f"  NOTE {q}" for q in quarantine[:40]]
    report = pathlib.Path(args.report)
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
