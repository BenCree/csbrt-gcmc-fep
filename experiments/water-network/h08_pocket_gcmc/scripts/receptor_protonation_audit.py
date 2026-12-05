#!/usr/bin/env python3
"""What the duplicate atom names in the H08 receptor are, and what they imply about charge.

WHY THIS EXISTS. `prepare_ev71_system.py` line 275 refuses the receptor with
`Duplicate atom name 'H' in receptor residue ('A', '   7', ' ')`, and that message says which
residue but not what the two atoms are or what naming them properly would commit the run to.
This reports both, so the decision is between stated alternatives.

IT DECIDES NOTHING AND WRITES NO CORRECTED RECEPTOR. A histidine protonation state is the
project owner's decision, and here it is worth a whole-protein charge: a doubly protonated
histidine carries +1 where a singly protonated one carries 0.

WHAT IS MEASURED. For every residue holding two or more atoms with one name, each of those
atoms is matched to its nearest heavy atom in the same residue and the distance is reported, so
whether a hydrogen named `H` is the backbone amide hydrogen or a side-chain one is read off the
geometry rather than off the name. A column name is a claim, not evidence. For histidine the
two ring nitrogens are then checked for an attached hydrogen within a declared bond length, and
the residue is reported as carrying hydrogen on ND1 only, NE2 only, or BOTH, which is the
doubly protonated form.

No threshold here is anyone's but ours: `--bond-angstrom`, the distance below which a hydrogen
counts as attached, defaults to 1.3 A, which is comfortably above an N-H bond of about 1.01 A
and below any non-bonded contact. It is reported on every row.
"""

from __future__ import annotations

import argparse
import json
import math
from collections import defaultdict
from pathlib import Path

HEAVY = {"C", "N", "O", "S", "P"}


def parse_atoms(path: Path) -> list[dict]:
    atoms = []
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        atoms.append(
            {
                "serial": line[6:11].strip(),
                "name": line[12:16].strip(),
                "resname": line[17:20].strip(),
                "chain": line[21],
                "resseq": line[22:26].strip(),
                "icode": line[26],
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
                "element": (line[76:78].strip() or line[12:16].strip()[:1]).upper(),
            }
        )
    return atoms


def distance(a: dict, b: dict) -> float:
    return math.sqrt((a["x"] - b["x"]) ** 2 + (a["y"] - b["y"]) ** 2 + (a["z"] - b["z"]) ** 2)


def options() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument(
        "--bond-angstrom",
        type=float,
        default=1.3,
        help="Hydrogen within this of a nitrogen counts as attached. Our choice, no source.",
    )
    parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    opt = options()
    atoms = parse_atoms(opt.receptor)

    residues: dict[tuple, list[dict]] = defaultdict(list)
    for atom in atoms:
        residues[(atom["chain"], atom["resseq"], atom["icode"], atom["resname"])].append(atom)

    duplicates = []
    for key, members in sorted(residues.items()):
        names: dict[str, list[dict]] = defaultdict(list)
        for atom in members:
            names[atom["name"]].append(atom)
        heavy = [a for a in members if a["element"] in HEAVY]
        for name, group in sorted(names.items()):
            if len(group) < 2:
                continue
            entries = []
            for atom in group:
                nearest = min(heavy, key=lambda h: distance(atom, h)) if heavy else None
                entries.append(
                    {
                        "serial": atom["serial"],
                        "nearest_heavy_atom": None if nearest is None else nearest["name"],
                        "nearest_heavy_atom_angstrom": None
                        if nearest is None
                        else round(distance(atom, nearest), 3),
                    }
                )
            duplicates.append(
                {
                    "chain": key[0],
                    "resseq": key[1],
                    "insertion_code": key[2].strip(),
                    "resname": key[3],
                    "duplicated_name": name,
                    "count": len(group),
                    "atoms": entries,
                }
            )

    histidines = []
    for key, members in sorted(residues.items()):
        if key[3] not in {"HIS", "HID", "HIE", "HIP"}:
            continue
        by_name = {a["name"]: a for a in members}
        hydrogens = [a for a in members if a["element"] == "H"]
        state = {}
        for nitrogen in ("ND1", "NE2"):
            if nitrogen not in by_name:
                state[nitrogen] = None
                continue
            attached = [
                {"name": h["name"], "angstrom": round(distance(by_name[nitrogen], h), 3)}
                for h in hydrogens
                if distance(by_name[nitrogen], h) <= opt.bond_angstrom
            ]
            state[nitrogen] = attached
        both = bool(state.get("ND1")) and bool(state.get("NE2"))

        # TWO READINGS, AND THEY DISAGREE ON THIS FILE. Reporting only one of them is how a
        # wrong charge stays invisible, and reporting only the geometric one is a mistake this
        # file's first version made.
        #
        #   BY ATOM NAME, which is what `prepare_ev71_system.normalize_receptor` uses
        #   (`has_hd1 = "HD1" in atoms; has_he2 = "HE2" in atoms`) and what an inventory that
        #   looks for HD1 and HE2 will report.
        #
        #   BY GEOMETRY, which asks whether a hydrogen is within a bond length of each ring
        #   nitrogen whatever that hydrogen is called.
        #
        # On recfinal_h08.pdb nine histidines carry HD1 and a SECOND hydrogen named `H`, not
        # `HE2`, sitting 1.010 A from NE2. By name they are HID and carry 0; by geometry they
        # are doubly protonated and carry +1. Neither reading is wrong about what it measures
        # and the file is internally inconsistent, which is also why the preparation refuses it
        # with a duplicate atom name.
        by_name_nd1 = "HD1" in by_name
        by_name_ne2 = "HE2" in by_name
        name_template = {
            (True, True): "HIP",
            (True, False): "HID",
            (False, True): "HIE",
            (False, False): None,
        }[(by_name_nd1, by_name_ne2)]
        geometry_template = {
            (True, True): "HIP",
            (True, False): "HID",
            (False, True): "HIE",
            (False, False): None,
        }[(bool(state.get("ND1")), bool(state.get("NE2")))]

        histidines.append(
            {
                "chain": key[0],
                "resseq": key[1],
                "resname": key[3],
                "hydrogen_on_nd1": state.get("ND1"),
                "hydrogen_on_ne2": state.get("NE2"),
                "doubly_protonated_by_geometry": both,
                "has_hd1_by_name": by_name_nd1,
                "has_he2_by_name": by_name_ne2,
                "template_by_atom_name": name_template,
                "template_by_geometry": geometry_template,
                "charge_by_atom_name": 1 if name_template == "HIP" else 0,
                "charge_by_geometry": 1 if geometry_template == "HIP" else 0,
                "readings_agree": name_template == geometry_template,
            }
        )

    doubly = [h for h in histidines if h["doubly_protonated_by_geometry"]]
    disagreeing = [h for h in histidines if not h["readings_agree"]]
    charge_by_name = sum(h["charge_by_atom_name"] for h in histidines)
    charge_by_geometry = sum(h["charge_by_geometry"] for h in histidines)
    report = {
        "receptor": str(opt.receptor.resolve()),
        "bond_angstrom": opt.bond_angstrom,
        "bond_angstrom_source": "our choice, no source",
        "n_atoms": len(atoms),
        "n_residues": len(residues),
        "n_residues_with_a_duplicated_atom_name": len(duplicates),
        "duplicates": duplicates,
        "n_histidines": len(histidines),
        "histidines": histidines,
        "histidine_charge_by_atom_name": charge_by_name,
        "histidine_charge_by_geometry": charge_by_geometry,
        "n_histidines_doubly_protonated_by_geometry": len(doubly),
        "n_histidines_where_the_two_readings_disagree": len(disagreeing),
        "readings_agree": not disagreeing,
        "which_reading_the_preparation_uses": (
            "atom name. prepare_ev71_system.normalize_receptor does "
            "`has_hd1 = \"HD1\" in atoms; has_he2 = \"HE2\" in atoms` and infers HIP, HID or "
            "HIE from that pair, so a hydrogen bonded to NE2 but NOT NAMED HE2 is invisible to "
            "it and the residue is built as HID."
        ),
        "decision_note": (
            "THIS FILE DECIDES NOTHING AND IT REPORTS TWO READINGS BECAUSE THEY CAN DISAGREE. "
            "By atom name, which is what the preparation uses, a histidine is HIP only if the "
            "atoms HD1 and HE2 are both present. By geometry it is doubly protonated if a "
            "hydrogen lies within a bond length of each ring nitrogen, whatever it is called. "
            "Where the two differ the file is internally inconsistent and the right action is "
            "to re-protonate it explicitly rather than to pick a reading: quoting either one "
            "alone states a charge the other denies."
        ),
    }
    opt.report.parent.mkdir(parents=True, exist_ok=True)
    opt.report.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k not in {"duplicates", "histidines"}},
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
