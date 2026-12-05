#!/usr/bin/env python
"""The pocket as deposited: is the ligand in the receptor's frame, and how much water is there?

    python pocket_before.py --receptor <recfinal_h08.pdb> --ligand <lig_h.sdf> \
        --radius 10.0 --contact 4.0 --out data/pocket_before.csv --report data/pocket_before.json

TWO THINGS, AND THE FIRST ONE GATES THE SECOND.

IS THE PAIR IN ONE FRAME? A ligand file and a receptor file can hold coordinates in different
frames and nothing raises: this lab has a recorded case of a ligand carrying hydrogens sitting
in a different frame from its receptor, which did not crash and produced plausible numbers. The
check is geometric and it is made here rather than assumed. recfinal_h08.pdb declares
CRYST1 76.720 113.110 145.550 and lig_h.sdf carries a `pdb_header` property declaring
CRYST1 102.838 cubic, so the two files do NOT agree about their box and the pairing has to be
established from the coordinates themselves.

A ligand bound in a pocket has many protein heavy atoms within a few angstroms of it. A ligand
in the wrong frame has none, or a number that makes no chemical sense. The count of protein
heavy atoms within `--contact` of any ligand heavy atom, and the closest approach, are the
evidence. No threshold is applied here and no pass or fail is emitted: the numbers are reported
and what they mean is for the reader and for a claim.

HOW MUCH WATER IS ALREADY THERE? This is the "before" of the owner's before-and-after: the
number of DEPOSITED WATER MOLECULES within `--radius` of the ligand centroid, which is the same
region Loch would place its GCMC sphere on, since Loch centres its sphere on the ligand. It is
counted as OXYGENS, one per molecule, never as HETATM records: recfinal_h08.pdb holds 750 HETATM
records which are 250 oxygens and 500 hydrogens, and counting records would overstate the water
by a factor of three.

No periodic imaging is applied. Both files hold one deposited pose in one frame, the CRYST1
records disagree with each other, and neither describes a cell these coordinates were wrapped
into. Applying a minimum image under a box that does not describe the data would be a
correction to the wrong thing; the separations are therefore plain Euclidean and this paragraph
is why.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np

WATER_NAMES = {"HOH", "WAT", "TIP3", "SOL", "DOD"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument("--ligand", type=Path, required=True, help="Single-record SDF")
    parser.add_argument("--radius", type=float, required=True, help="Sphere radius in angstrom")
    parser.add_argument("--contact", type=float, required=True, help="Contact distance in angstrom")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args()


def read_pdb(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Protein heavy-atom coordinates, and deposited water oxygen coordinates."""
    protein: list[list[float]] = []
    waters: list[list[float]] = []
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        element = line[76:78].strip().upper()
        xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
        if line[17:20].strip() in WATER_NAMES:
            if element == "O":
                waters.append(xyz)
        elif line.startswith("ATOM  ") and element != "H":
            protein.append(xyz)
    return np.asarray(protein, dtype=np.float64), np.asarray(waters, dtype=np.float64)


def read_sdf_heavy_atoms(path: Path) -> np.ndarray:
    """Heavy-atom coordinates of the first record of a V2000 SDF."""
    lines = path.read_text().splitlines()
    if len(lines) < 4:
        raise SystemExit(f"{path} is too short to be an SDF")
    counts = lines[3]
    n_atoms = int(counts[0:3])
    coordinates = []
    for line in lines[4 : 4 + n_atoms]:
        element = line[31:34].strip()
        if element == "H":
            continue
        coordinates.append([float(line[0:10]), float(line[10:20]), float(line[20:30])])
    if not coordinates:
        raise SystemExit(f"No heavy atoms in {path}")
    return np.asarray(coordinates, dtype=np.float64)


def main() -> None:
    opt = parse_args()
    protein, waters = read_pdb(opt.receptor)
    ligand = read_sdf_heavy_atoms(opt.ligand)
    if protein.size == 0:
        raise SystemExit(f"No protein heavy atoms in {opt.receptor}")

    separation = np.linalg.norm(protein[:, None, :] - ligand[None, :, :], axis=2)
    per_protein_atom = separation.min(axis=1)
    contacts = int(np.count_nonzero(per_protein_atom <= opt.contact))
    closest = float(separation.min())

    centroid = ligand.mean(axis=0)
    if waters.size:
        water_distance = np.linalg.norm(waters - centroid[None, :], axis=1)
        in_sphere = int(np.count_nonzero(water_distance <= opt.radius))
        nearest_water = float(water_distance.min())
    else:
        water_distance = np.empty(0)
        in_sphere = 0
        nearest_water = float("nan")

    with opt.out.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["quantity", "value", "unit"])
        writer.writerow(["protein_heavy_atoms_within_contact", contacts, "1"])
        writer.writerow(["closest_protein_ligand_approach", f"{closest:.4f}", "0.1 nm"])
        writer.writerow(["deposited_waters_within_radius", in_sphere, "1"])
        writer.writerow(["deposited_waters_in_structure", len(waters), "1"])
        writer.writerow(["nearest_deposited_water", f"{nearest_water:.4f}", "0.1 nm"])

    opt.report.write_text(
        json.dumps(
            {
                "receptor": str(opt.receptor.resolve()),
                "ligand": str(opt.ligand.resolve()),
                "contact_angstrom": opt.contact,
                "radius_angstrom": opt.radius,
                "ligand_heavy_atoms": int(ligand.shape[0]),
                "protein_heavy_atoms": int(protein.shape[0]),
                "protein_heavy_atoms_within_contact": contacts,
                "closest_protein_ligand_approach_angstrom": closest,
                "ligand_centroid_angstrom": centroid.tolist(),
                "deposited_water_molecules_in_structure": int(len(waters)),
                "deposited_water_molecules_within_radius": in_sphere,
                "nearest_deposited_water_angstrom": nearest_water,
                "imaging": (
                    "None. The two files disagree about their CRYST1 box and neither describes "
                    "a cell these coordinates were wrapped into, so separations are plain "
                    "Euclidean."
                ),
                "interpretation_note": (
                    "This file reports numbers and applies no threshold. A bound ligand has "
                    "many protein heavy atoms within a few angstroms and a closest approach of "
                    "roughly 3 to 4 A; a ligand in a different frame has none and a closest "
                    "approach of tens of angstroms. "
                    "`deposited_water_molecules_within_radius` is the BEFORE of the "
                    "before-and-after comparison, counted as oxygens, one per molecule."
                ),
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
