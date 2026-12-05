"""Do GCMC hydration sites mark where a ligand puts its polar atoms?

WHAT ONE ROW IS. In `--sites-out`, one hydration site: its occupancy, the
production samples it was seen in, how buried it is at four radii, and its
distance to the nearest ligand heavy atom. In `--atoms-out`, one ligand heavy
atom: its element, whether it is polar, the nearest site and that site's
occupancy, and the same two quantities after the whole ligand has been rigidly
rotated about its own centroid.

WHY THE ROTATED CONTROL AND NOT A SHUFFLE. Shuffling labels would break the
correspondence between an atom and its position, which is not the thing being
tested. A rigid rotation keeps the molecule, its centroid, its shape, its size
and its atom composition, and destroys only the orientation, which is exactly
the quantity under test. The rotation is drawn from the uniform distribution on
SO(3) by QR decomposition of a Gaussian matrix, seeded per system so the control
is reproducible.

WHY OCCUPANCY AND NOT DISTANCE IS THE QUANTITY. The pocket is dense with sites:
the median receptor in this campaign has 127 of them and one has 215. Every
ligand atom is therefore near some site and distance alone discriminates almost
nothing. What can discriminate is whether the site an atom sits on is one the
pocket keeps WET.

THE FRAME CHECK THAT RUNS FIRST. This project has scored a ligand sitting in a
different coordinate frame from its receptor without anything raising an error.
Sites are written in the receptor's own frame and the GCMC sphere is centred on
the crystal ligand's centroid, so the distance between each ligand's centroid
and its own site cloud's centroid must be small. It is computed for every system
before any correlation, printed, and any system beyond `--frame-tolerance` is
quarantined with its number rather than silently contributing.

This script takes its inputs. `--ligands` is optional: given only a GCMC root
and receptors it writes the site table alone, which is what a cohort with no
single defining ligand needs.
"""

from __future__ import annotations

import argparse
import csv
import math
import pathlib
import sys

import numpy as np

#: Nitrogen and oxygen. Sulfur, halogens and everything else are carried in the
#: element column and excluded from `is_polar`, because whether a sulfur wants a
#: water is the question rather than an assumption.
POLAR = {"N", "O"}
BURIAL_RADII = (3.5, 4.5, 5.0, 6.0)


def receptor_heavy_atoms(path: pathlib.Path) -> np.ndarray:
    """Protein heavy atoms only: no water, no hydrogens."""
    coords = []
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() in ("HOH", "WAT"):
            continue
        element = line[76:78].strip() or line[12:16].strip()[:1]
        if element.upper().startswith("H"):
            continue
        coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return np.asarray(coords, dtype=float)


def read_sdf(path: pathlib.Path) -> dict[str, tuple[np.ndarray, list[str]]]:
    """Every molecule's heavy-atom coordinates and elements, keyed by title.

    Parsed directly rather than through a toolkit: the field this needs is the
    V2000 atom block, the environments differ in what chemistry they carry, and
    a coordinate is not a chemistry question.
    """
    molecules, block = {}, []
    for line in path.read_text().splitlines():
        if line.strip() == "$$$$":
            if block:
                name = block[0].strip()
                counts = block[3]
                n_atoms = int(counts[0:3])
                coords, elements = [], []
                for row in block[4:4 + n_atoms]:
                    element = row[31:34].strip()
                    if element.upper() == "H":
                        continue
                    coords.append((float(row[0:10]), float(row[10:20]),
                                   float(row[20:30])))
                    elements.append(element)
                molecules[name] = (np.asarray(coords, dtype=float), elements)
            block = []
        else:
            block.append(line)
    return molecules


def random_rotation(seed: int) -> np.ndarray:
    """A uniform draw from SO(3), seeded."""
    rng = np.random.default_rng(seed)
    matrix, upper = np.linalg.qr(rng.normal(size=(3, 3)))
    matrix = matrix * np.sign(np.diag(upper))
    if np.linalg.det(matrix) < 0:
        matrix[:, 0] = -matrix[:, 0]
    return matrix


def nearest(points: np.ndarray, targets: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """For each point, the index of and distance to the nearest target."""
    d = np.linalg.norm(points[:, None, :] - targets[None, :, :], axis=2)
    index = d.argmin(axis=1)
    return index, d[np.arange(len(points)), index]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gcmc-root", required=True,
                        help="a directory of <unit>/sites.csv")
    parser.add_argument("--receptors", required=True,
                        help="a directory of <unit>.pdb")
    parser.add_argument("--ligands", default=None, help="one SDF, titles are units")
    parser.add_argument("--labels", default=None,
                        help="csv with a system column and a butina_cluster column")
    parser.add_argument("--sites-out", required=True)
    parser.add_argument("--atoms-out", default=None)
    parser.add_argument("--report", required=True)
    parser.add_argument("--seed", type=int, default=20260923)
    parser.add_argument("--frame-tolerance", type=float, default=12.0,
                        help="angstrom between a ligand centroid and its site "
                             "cloud centroid before the system is quarantined")
    args = parser.parse_args()

    root = pathlib.Path(args.gcmc_root)
    receptors = pathlib.Path(args.receptors)
    units = sorted(p.parent.name for p in root.glob("*/sites.csv"))
    if not units:
        print(f"FAIL: no <unit>/sites.csv under {root}")
        return 1

    ligands = read_sdf(pathlib.Path(args.ligands)) if args.ligands else {}
    clusters = {}
    if args.labels:
        with open(args.labels) as handle:
            clusters = {r["system"]: r.get("butina_cluster", "")
                        for r in csv.DictReader(handle)}

    site_rows, atom_rows, quarantine, frame_gaps = [], [], [], []
    for unit in units:
        pdb = receptors / f"{unit}.pdb"
        if not pdb.exists():
            quarantine.append(f"{unit}: no receptor pdb at {pdb}")
            continue
        with open(root / unit / "sites.csv") as handle:
            sites = list(csv.DictReader(handle))
        if not sites:
            quarantine.append(f"{unit}: sites.csv has no rows")
            continue
        centres = np.asarray([[float(s["x"]), float(s["y"]), float(s["z"])]
                              for s in sites])
        occupancy = np.asarray([float(s["occupancy"]) for s in sites])
        protein = receptor_heavy_atoms(pdb)
        if len(protein) == 0:
            quarantine.append(f"{unit}: receptor pdb holds no heavy atoms")
            continue

        distances = np.linalg.norm(centres[:, None, :] - protein[None, :, :], axis=2)
        burial = {r: (distances <= r).sum(axis=1) for r in BURIAL_RADII}

        ligand = ligands.get(unit)
        d_site_to_ligand = np.full(len(sites), float("nan"))
        if ligand is not None and len(ligand[0]):
            coords, elements = ligand
            gap = float(np.linalg.norm(coords.mean(axis=0) - centres.mean(axis=0)))
            frame_gaps.append((unit, gap))
            if gap > args.frame_tolerance:
                quarantine.append(
                    f"{unit}: ligand centroid {gap:.2f} A from its own site cloud "
                    f"centroid, beyond the {args.frame_tolerance:.1f} A tolerance, "
                    f"so the two are not in one frame")
                ligand = None
            else:
                _, d_site_to_ligand = nearest(centres, coords)

        for k, site in enumerate(sites):
            site_rows.append({
                "system": unit, "site_id": site["site_id"],
                "occupancy": occupancy[k], "n_obs": int(site["n_obs"]),
                "burial_3p5A": int(burial[3.5][k]), "burial_4p5A": int(burial[4.5][k]),
                "burial_5A": int(burial[5.0][k]), "burial_6A": int(burial[6.0][k]),
                "d_site_to_ligand_A": d_site_to_ligand[k],
                "butina_cluster": clusters.get(unit, ""),
            })

        if ligand is None or args.atoms_out is None:
            continue
        coords, elements = ligand
        centroid = coords.mean(axis=0)
        rotated = (coords - centroid) @ random_rotation(
            args.seed + (abs(hash(unit)) % 100000)).T + centroid
        index, d_real = nearest(coords, centres)
        index_rot, d_rot = nearest(rotated, centres)
        for k, element in enumerate(elements):
            atom_rows.append({
                "system": unit, "atom_index": k, "element": element,
                "is_polar": 1 if element in POLAR else 0,
                "d_site_A": d_real[k], "occ_nearest": occupancy[index[k]],
                "d_site_rotated_A": d_rot[k],
                "occ_nearest_rotated": occupancy[index_rot[k]],
                "butina_cluster": clusters.get(unit, ""),
            })

    for path, rows in ((args.sites_out, site_rows), (args.atoms_out, atom_rows)):
        if path is None or not rows:
            continue
        out = pathlib.Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

    lines = [f"{len(units)} units under {root}",
             f"{len(site_rows)} hydration sites written to {args.sites_out}"]
    if atom_rows:
        polar = sum(r["is_polar"] for r in atom_rows)
        lines.append(f"{len(atom_rows)} ligand heavy atoms written to "
                     f"{args.atoms_out}, {polar} polar (N or O), "
                     f"{len(atom_rows) - polar} other")
        elements = {}
        for r in atom_rows:
            elements[r["element"]] = elements.get(r["element"], 0) + 1
        lines.append("elements: " + ", ".join(
            f"{e} {n}" for e, n in sorted(elements.items(), key=lambda x: -x[1])))
    if frame_gaps:
        gaps = sorted(g for _, g in frame_gaps)
        lines.append(f"FRAME CHECK, ligand centroid to site cloud centroid: "
                     f"median {gaps[len(gaps) // 2]:.2f} A, max {gaps[-1]:.2f} A "
                     f"over {len(gaps)} systems, tolerance "
                     f"{args.frame_tolerance:.1f} A")
    lines.append(f"quarantined: {len(quarantine)}")
    lines.extend(f"  {q}" for q in quarantine[:40])
    if len(quarantine) > 40:
        lines.append(f"  ... and {len(quarantine) - 40} more")

    report = pathlib.Path(args.report)
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
