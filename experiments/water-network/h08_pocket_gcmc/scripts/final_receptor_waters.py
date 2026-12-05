#!/usr/bin/env python3
"""Produce the final receptor for one arm: deposited water dropped, or put back.

THE PROTONATION STEP ALREADY DROPS THE WATER. `of3_protonate.py` keeps crystallographic waters
only with `--keep-waters`, and it is not passed, so the re-protonated receptor carries none.
`drop` is therefore a copy, and `keep` is the one that does work: the 250 deposited water
molecules from the source structure are appended as ATOM records before the TER.

WHY THE KEEP ARM IS EXPECTED TO BE REFUSED DOWNSTREAM, AND WHY IT IS STILL BUILT AND RUN.
Reading the pipeline says it cannot work: `prepare_ev71_system.normalize_receptor` rejects every
HETATM record outright and rejects any ATOM record whose residue name is not one of the twenty
standard amino acids, and `WAT` is neither. `moshe/references/porting.md` states the same thing
as the pipeline's intent: "no HETATM | crystallographic waters | drop them; tleap solvates and
GCMC re-places pocket waters". Reading a file tells you what it says, not whether it is true, so
the arm is built and submitted and the refusal is recorded from the run rather than asserted
from the source. If it is refused, that is the finding; if it is not, the reading was wrong.

NOTHING IS MOVED. Coordinates are copied verbatim from the source structure.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

WATER_NAMES = {"WAT", "HOH", "TIP3", "SOL"}


def options() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protein", type=Path, required=True, help="The adapted, waterless receptor")
    parser.add_argument("--source", type=Path, required=True, help="The original structure, read only")
    parser.add_argument("--waters", required=True, choices=("drop", "keep"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    opt = options()
    protein_lines = opt.protein.read_text().splitlines(keepends=True)

    carried = [
        line
        for line in protein_lines
        if line.startswith(("ATOM  ", "HETATM")) and line[17:20].strip() in WATER_NAMES
    ]
    if carried:
        raise SystemExit(
            f"{opt.protein} already carries {len(carried)} water records; this script expects "
            "the waterless output of the protonation step and will not guess which water is "
            "which."
        )

    water_lines: list[str] = []
    if opt.waters == "keep":
        for line in opt.source.read_text().splitlines(keepends=True):
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            if line[17:20].strip() not in WATER_NAMES:
                continue
            # Written as ATOM rather than HETATM only so the refusal downstream is about the
            # residue name and not about the record type; both are refused and the arm is run
            # to find out which one it hits first.
            water_lines.append("ATOM  " + line[6:])

    out: list[str] = []
    inserted = False
    for line in protein_lines:
        if line.startswith("TER") and not inserted:
            out.extend(water_lines)
            inserted = True
        out.append(line)
    if water_lines and not inserted:
        raise SystemExit(f"No TER record in {opt.protein}; cannot place the water records")

    # REBUILD THE TER RECORD, AND IT HAS TO HAPPEN HERE BECAUSE THIS STEP IS LAST.
    # `prepare_ev71_system.normalize_receptor` requires the TER to name the final residue
    # (chain in column 22, residue number in 23-26) and refuses a bare one with "Receptor TER
    # does not identify the final residue". `of3_protonate.fix_ter_records` does exactly this,
    # but it runs before the CYS363 fix, which rewrites the file through a different writer and
    # emits a bare `TER` again; job 110438 failed on precisely that. The construction below is
    # of3_protonate.fix_ter_records', applied after every other step has had its turn.
    ter_rebuilt = 0
    previous: str | None = None
    for index, line in enumerate(out):
        if line.startswith(("ATOM  ", "HETATM")):
            previous = line
        elif line.startswith("TER") and previous is not None:
            if len(line.rstrip()) > 26:
                continue
            serial = int(previous[6:11]) + 1
            out[index] = (
                "TER   "
                + f"{serial:>5}"
                + " " * 6
                + f"{previous[17:20]:>3}"
                + " "
                + previous[21]
                + f"{previous[22:26]:>4}"
                + previous[26]
                + "\n"
            )
            ter_rebuilt += 1

    opt.out.parent.mkdir(parents=True, exist_ok=True)
    opt.out.write_text("".join(out))

    oxygens = sum(1 for line in water_lines if line[12:16].strip() in {"O", "OW", "OH2"})
    report = {
        "protein_source": str(opt.protein.resolve()),
        "water_source": str(opt.source.resolve()),
        "output": str(opt.out.resolve()),
        "waters": opt.waters,
        "water_atom_records_written": len(water_lines),
        "water_molecules_written": oxygens,
        "protein_atom_records": sum(1 for line in protein_lines if line.startswith("ATOM  ")),
        "ter_records_rebuilt": ter_rebuilt,
        "ter_note": (
            "prepare_ev71_system.normalize_receptor requires the TER to name the final "
            "residue. of3_protonate.fix_ter_records does this, but it runs before the CYS363 "
            "fix, whose writer emits a bare TER again; job 110438 failed on that. Rebuilt here "
            "because this step is last."
        ),
        "note": (
            "The protonation step drops crystallographic water, so `drop` is a copy. `keep` "
            "re-attaches it and is expected to be refused by "
            "prepare_ev71_system.normalize_receptor, which accepts no HETATM record and no "
            "ATOM record outside the twenty standard amino acids. It is built and submitted so "
            "the refusal is recorded from a run rather than asserted from reading the source."
        ),
    }
    opt.report.parent.mkdir(parents=True, exist_ok=True)
    opt.report.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
