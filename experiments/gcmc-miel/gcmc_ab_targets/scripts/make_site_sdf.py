#!/usr/bin/env python3
"""One single-record SDF per target holding the heavy atoms of EVERY crystal ligand of the series.

Why this exists. `gcmc_apo.py` reads `--autobox-sdf` by column and uses the first record only, to
take a centroid for the 8 A GCMC sphere. A congeneric series does not sit in one sub-pocket, so a
sphere centred on the first ligand is a sphere centred on whichever ligand the benchmark happened to
write first. The union of the series is the same site the docking box was built from
(`funnel_pilot/scripts/prepare_targets.py`, pocket box = bounding box of all crystal ligands plus
6 A each side), so the water placement and the docking see the same pocket.

The output is not a molecule. It is a bag of atoms in one V2000 record, written to be read by a
parser that wants coordinates and an element column and nothing else. It is never docked, never
sanitised and never scored.

    python make_site_sdf.py --ligands <ligands.sdf> --out <site.sdf> --target <name>
"""
from __future__ import annotations

import argparse
import os


def heavy_atoms(sdf_text: str) -> list:
    """[(x, y, z, element), ...] over every record, hydrogens dropped."""
    out = []
    for block in sdf_text.split("$$$$"):
        lines = block.strip("\n").splitlines()
        if len(lines) < 4:
            continue
        # The counts line is the fourth of a record. A leading blank line from the split shifts it.
        start = next((i for i, ln in enumerate(lines[:6]) if ln[34:39].strip() in ("V2000", "V3000")), None)
        if start is None:
            continue
        if lines[start][34:39].strip() == "V3000":
            raise SystemExit("V3000 SDF: this parser reads V2000 only, which is what PLBenchmark ships")
        n_atoms = int(lines[start][:3])
        for ln in lines[start + 1:start + 1 + n_atoms]:
            el = ln[31:34].strip()
            if el == "H":
                continue
            out.append((float(ln[0:10]), float(ln[10:20]), float(ln[20:30]), el))
    return out


def write_record(atoms: list, name: str) -> str:
    head = f"{name}_site\n  union of crystal ligand heavy atoms, not a molecule\n\n"
    counts = f"{len(atoms):3d}  0  0  0  0  0  0  0  0  0999 V2000\n"
    body = "".join(f"{x:10.4f}{y:10.4f}{z:10.4f} {el:<3s} 0  0  0  0  0  0  0  0  0  0  0  0\n"
                   for x, y, z, el in atoms)
    return head + counts + body + "M  END\n$$$$\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--ligands", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--target", required=True)
    a = ap.parse_args(argv)

    with open(a.ligands) as fh:
        atoms = heavy_atoms(fh.read())
    if not atoms:
        raise SystemExit(f"FAIL: no heavy atoms read from {a.ligands}")
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as fh:
        fh.write(write_record(atoms, a.target))
    cx = sum(x for x, _, _, _ in atoms) / len(atoms)
    cy = sum(y for _, y, _, _ in atoms) / len(atoms)
    cz = sum(z for _, _, z, _ in atoms) / len(atoms)
    print(f"{a.target}: {len(atoms)} heavy atoms from every crystal ligand, "
          f"centroid ({cx:.3f}, {cy:.3f}, {cz:.3f}) -> {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
