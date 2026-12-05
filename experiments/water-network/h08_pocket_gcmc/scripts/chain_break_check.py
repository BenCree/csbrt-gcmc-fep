#!/usr/bin/env python3
"""Is the receptor's backbone physically continuous, or is a break numbered over?

`prepare_ev71_system.normalize_receptor` checks that the residue numbering is CONSECUTIVE and
that there is exactly one TER. Neither is a statement about geometry: a chain can be numbered
1, 2, 3 with a 15 A gap between residue 2's C and residue 3's N, and the audit passes. tleap
then builds a peptide bond across the gap, which is a bond that does not exist, and every
number downstream inherits it.

THIS IS NOT HYPOTHETICAL IN THIS PROGRAMME. `protein_prep/README.md` describes 7DLI as having
"a physical chain break between Ser395 and His396 (14.8 A Ca-Ca) that is numbered over in the
file", and the whole Boltz loop-modelling workflow exists to close it.
`/home/ben/code/projects/targets/cry1/experiments/halogen_walk/` capped two unmodelled breaks
in the campaign receptor with neutral ACE and NME, the project owner's decision of 2026-11-16.
The H08 receptor here is a different file and has never been checked.

WHAT IS MEASURED. The C-to-N distance between every pair of consecutive residues in the chain,
and the Ca-to-Ca distance beside it. A peptide bond is about 1.33 A; this reports the largest
and lists every pair beyond a declared bound. NO REPAIR IS MADE AND NOTHING IS CAPPED: the
preparation audit refuses ACE and NME residues anyway, so a break here is a decision for the
project owner and not something to work around.

The bound defaults to 2.0 A, which is OUR CHOICE, NO SOURCE: it is comfortably above a peptide
bond's 1.33 A and far below any real gap. It is reported on the row.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

WATER_NAMES = {"WAT", "HOH", "TIP3", "SOL"}


def backbone(path: Path) -> list[dict]:
    residues: dict[tuple, dict] = {}
    order: list[tuple] = []
    for line in path.read_text().splitlines():
        if not line.startswith("ATOM  "):
            continue
        resname = line[17:20].strip()
        if resname in WATER_NAMES:
            continue
        name = line[12:16].strip()
        key = (line[21], int(line[22:26]), line[26])
        if key not in residues:
            residues[key] = {"chain": key[0], "resseq": key[1], "resname": resname}
            order.append(key)
        if name in {"N", "C", "CA"}:
            residues[key][name] = (
                float(line[30:38]),
                float(line[38:46]),
                float(line[46:54]),
            )
    return [residues[key] for key in order]


def distance(a, b) -> float:
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def options() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument(
        "--max-peptide-angstrom",
        type=float,
        default=2.0,
        help="Above this, consecutive residues are reported as not bonded. Our choice, no source.",
    )
    parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args()


def main() -> int:
    opt = options()
    residues = backbone(opt.receptor)
    links = []
    missing = []
    for before, after in zip(residues, residues[1:]):
        if "C" not in before or "N" not in after:
            missing.append(
                f"{before['chain']}{before['resseq']}->{after['chain']}{after['resseq']}"
            )
            continue
        peptide = distance(before["C"], after["N"])
        alpha = (
            distance(before["CA"], after["CA"])
            if "CA" in before and "CA" in after
            else None
        )
        links.append(
            {
                "from": f"{before['chain']}{before['resseq']}{before['resname']}",
                "to": f"{after['chain']}{after['resseq']}{after['resname']}",
                "c_to_n_angstrom": round(peptide, 3),
                "ca_to_ca_angstrom": None if alpha is None else round(alpha, 3),
                "bonded": peptide <= opt.max_peptide_angstrom,
            }
        )

    breaks = [link for link in links if not link["bonded"]]
    report = {
        "receptor": str(opt.receptor.resolve()),
        "n_residues": len(residues),
        "n_consecutive_pairs": len(links),
        "max_peptide_angstrom_bound": opt.max_peptide_angstrom,
        "bound_source": "our choice, no source; a peptide bond is about 1.33 A",
        "max_c_to_n_angstrom": max((l["c_to_n_angstrom"] for l in links), default=None),
        "n_breaks": len(breaks),
        "breaks": breaks,
        "pairs_missing_a_backbone_atom": missing,
        "continuous": not breaks and not missing,
        "why": (
            "normalize_receptor checks that residue numbering is consecutive and that there is "
            "one TER. Neither is a statement about geometry, so a break numbered over passes "
            "it and tleap then builds a peptide bond that does not exist. 7DLI has exactly "
            "such a break at Ser395/His396, 14.8 A Ca-Ca, and halogen_walk capped two in the "
            "campaign receptor."
        ),
        "no_repair": (
            "Nothing is capped or repaired here. The preparation audit refuses ACE and NME "
            "residues, so a break is the project owner's decision, not an adapter's."
        ),
    }
    opt.report.parent.mkdir(parents=True, exist_ok=True)
    opt.report.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k != "breaks"}, indent=2,
                     sort_keys=True))
    for link in breaks:
        print(f"  BREAK {link['from']} -> {link['to']}: C-N {link['c_to_n_angstrom']} A, "
              f"CA-CA {link['ca_to_ca_angstrom']} A")
    return 0 if report["continuous"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
