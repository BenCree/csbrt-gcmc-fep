#!/usr/bin/env python3
"""Did re-protonation move any heavy atom? Measured, because pdb2pqr is allowed to.

WHY THIS IS NOT COVERED BY "NOTHING IS MOVED". The adapter and the water step move nothing and
say so, but they are the last two steps. PDB2PQR by default DEBUMPS and optimises the
hydrogen-bond network: `--nodebump` and `--noopt` exist precisely because the default does
both, and that optimisation can flip an Asn or Gln amide and rotate a histidine ring, which
moves heavy atoms. `of3_protonate.py` passes neither flag.

THIS MATTERS HERE FOR ONE SPECIFIC REASON. The H08 ligand pose was docked against the ORIGINAL
`recfinal_h08.pdb`. If re-protonation moved a pocket side chain, the pose is no longer the pose
that was docked, and the GCMC sphere is centred on that ligand. A displacement far from the
pocket is a modelling detail; one inside it changes the thing being measured.

So: every heavy atom is matched between the deposited structure and the final receptor by
(chain, residue number, atom name) and its displacement reported, with the maximum overall and
the maximum within a declared radius of the ligand centroid. NO THRESHOLD IS APPLIED and
nothing is rejected: the numbers are reported and whether they are acceptable is the project
owner's call.

Atoms present in one file and not the other are counted and listed rather than ignored, because
a residue that lost or gained a heavy atom would otherwise vanish from a comparison of the ones
that matched.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

WATER_NAMES = {"WAT", "HOH", "TIP3", "SOL"}


def heavy_atoms(path: Path) -> dict[tuple, tuple[float, float, float]]:
    atoms: dict[tuple, tuple[float, float, float]] = {}
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        name = line[12:16].strip()
        resname = line[17:20].strip()
        if resname in WATER_NAMES:
            continue
        element = (line[76:78].strip() or name[:1]).upper()
        if element == "H" or name.startswith("H"):
            continue
        key = (line[21], line[22:26].strip(), name)
        atoms[key] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    return atoms


def centroid(path: Path) -> tuple[float, float, float]:
    """The ligand centroid, from its SDF, over heavy atoms."""
    lines = path.read_text().splitlines()
    count = int(lines[3][0:3])
    points = []
    for line in lines[4 : 4 + count]:
        fields = line.split()
        if len(fields) >= 4 and fields[3] != "H":
            points.append((float(fields[0]), float(fields[1]), float(fields[2])))
    if not points:
        raise SystemExit("No heavy atoms read from the ligand SDF")
    n = len(points)
    return (
        sum(p[0] for p in points) / n,
        sum(p[1] for p in points) / n,
        sum(p[2] for p in points) / n,
    )


def options() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", type=Path, required=True)
    parser.add_argument("--final", type=Path, required=True)
    parser.add_argument("--ligand", type=Path, required=True)
    parser.add_argument("--pocket-radius", type=float, required=True)
    parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    opt = options()
    before = heavy_atoms(opt.original)
    after = heavy_atoms(opt.final)
    ligand = centroid(opt.ligand)

    shared = sorted(set(before) & set(after))
    only_before = sorted(set(before) - set(after))
    only_after = sorted(set(after) - set(before))

    moved = []
    for key in shared:
        a, b = before[key], after[key]
        distance = math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))
        to_ligand = math.sqrt(sum((a[i] - ligand[i]) ** 2 for i in range(3)))
        moved.append(
            {
                "atom": f"{key[0]}{key[1]}:{key[2]}",
                "displacement_angstrom": round(distance, 4),
                "distance_to_ligand_centroid_angstrom": round(to_ligand, 3),
                "in_pocket": to_ligand <= opt.pocket_radius,
            }
        )

    in_pocket = [m for m in moved if m["in_pocket"]]
    worst = sorted(moved, key=lambda m: -m["displacement_angstrom"])[:15]
    worst_in_pocket = sorted(in_pocket, key=lambda m: -m["displacement_angstrom"])[:15]

    report = {
        "original": str(opt.original.resolve()),
        "final": str(opt.final.resolve()),
        "ligand": str(opt.ligand.resolve()),
        "ligand_centroid_angstrom": [round(v, 4) for v in ligand],
        "pocket_radius_angstrom": opt.pocket_radius,
        "n_heavy_atoms_original": len(before),
        "n_heavy_atoms_final": len(after),
        "n_matched": len(shared),
        "n_only_in_original": len(only_before),
        "n_only_in_final": len(only_after),
        "only_in_original": [f"{k[0]}{k[1]}:{k[2]}" for k in only_before[:40]],
        "only_in_final": [f"{k[0]}{k[1]}:{k[2]}" for k in only_after[:40]],
        "max_displacement_angstrom": max((m["displacement_angstrom"] for m in moved), default=None),
        "mean_displacement_angstrom": round(
            sum(m["displacement_angstrom"] for m in moved) / len(moved), 6
        )
        if moved
        else None,
        "n_in_pocket": len(in_pocket),
        "max_displacement_in_pocket_angstrom": max(
            (m["displacement_angstrom"] for m in in_pocket), default=None
        ),
        "largest_displacements": worst,
        "largest_displacements_in_pocket": worst_in_pocket,
        "why": (
            "PDB2PQR debumps and optimises the hydrogen-bond network unless --nodebump and "
            "--noopt are passed, and of3_protonate.py passes neither, so heavy atoms MAY have "
            "moved. The H08 pose was docked against the original receptor and the GCMC sphere "
            "is centred on that ligand, so a displacement inside the pocket changes what is "
            "being measured while one far away does not."
        ),
        "no_threshold": (
            "No threshold is applied and nothing is rejected here. Whether these displacements "
            "are acceptable is the project owner's decision."
        ),
    }
    opt.report.parent.mkdir(parents=True, exist_ok=True)
    opt.report.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in report.items()
                      if k not in {"largest_displacements", "largest_displacements_in_pocket",
                                   "only_in_original", "only_in_final"}},
                     indent=2, sort_keys=True))
    print("largest displacements in the pocket:")
    for entry in worst_in_pocket[:8]:
        print(f"  {entry['atom']:>14}  {entry['displacement_angstrom']:.4f} A  "
              f"{entry['distance_to_ligand_centroid_angstrom']:.2f} A from the ligand")


if __name__ == "__main__":
    main()
