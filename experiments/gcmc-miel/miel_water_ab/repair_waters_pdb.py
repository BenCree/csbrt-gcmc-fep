"""Repair water PDBs written with the atom-name field one column too narrow.

WHAT WENT WRONG. `gcmc_apo.py --final-pdb` first wrote its HETATM lines without
the altLoc column, so every field from the residue name rightward sat one
column early: the residue name read "OH " instead of "HOH" and the chain
identifier occupied what should be the last character of the name. The
coordinates were never affected.

WHY IT MATTERED AND WHY IT DID NOT EXPLODE. Nothing raised. The file parsed,
the numbers were right, and every reader that selects water by residue name
matched nothing, so the water network came back EMPTY rather than wrong. That
is the better of the two failures and it is still a failure: an empty network
scored against a dry one would have shown water making no difference, which is
a result, and it would have been a result about a format.

This rewrites the affected files in place from their own coordinates, which are
trustworthy, and refuses files that are already correct so it cannot be run
twice into nonsense.
"""

from __future__ import annotations

import argparse
import pathlib
import sys


def looks_broken(text):
    """The signature: residue name at 18-20 is not a water, but 17-19 is."""
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            return (line[17:20].strip() not in ("HOH", "WAT", "SOL")
                    and line[16:19].strip() in ("HOH", "WAT", "SOL"))
    return False


def repair(text):
    out, serial, resseq, last = [], 1, 0, None
    for line in text.splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            if line.strip() == "END":
                out.append("END")
            continue
        # Read from the shifted layout the broken writer produced.
        element = (line[75:77].strip() or line[12:16].strip()[0]).upper()
        x, y, z = float(line[29:37]), float(line[37:45]), float(line[45:53])
        key = line[20:25]
        if key != last:
            resseq += 1
            last = key
        name = f" {element}{'' if element == 'O' else serial % 10}"
        out.append(
            "HETATM{:5d} {:<4}{:1}{:>3} {:1}{:4d}{:1}   "
            "{:8.3f}{:8.3f}{:8.3f}{:6.2f}{:6.2f}          {:>2}".format(
                serial % 100000, name, " ", "HOH", "W", resseq, " ",
                x, y, z, 1.00, 0.00, element))
        serial += 1
    return "\n".join(out) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True)
    parser.add_argument("--name", default="waters_final.pdb")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    repaired, already, empty = [], [], []
    for path in sorted(pathlib.Path(args.root).rglob(args.name)):
        text = path.read_text()
        if not any(l.startswith(("ATOM", "HETATM")) for l in text.splitlines()):
            empty.append(path)
            continue
        if not looks_broken(text):
            already.append(path)
            continue
        fixed = repair(text)
        waters = sum(1 for l in fixed.splitlines()
                     if l.startswith("HETATM") and l[17:20] == "HOH"
                     and l[76:78].strip() == "O")
        if not args.dry_run:
            path.write_text(fixed)
        repaired.append((path, waters))

    for path, waters in repaired:
        print(f"  repaired {path.parent.name}: {waters} waters")
    for path in already:
        print(f"  already correct: {path.parent.name}")
    for path in empty:
        print(f"  EMPTY, nothing to repair: {path.parent.name}")
    print(f"{len(repaired)} repaired, {len(already)} already correct, "
          f"{len(empty)} empty")
    return 0


if __name__ == "__main__":
    sys.exit(main())
