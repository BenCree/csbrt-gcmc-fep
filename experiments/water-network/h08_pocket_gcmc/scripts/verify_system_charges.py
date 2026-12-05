#!/usr/bin/env python3
"""Read per-residue charge out of the BUILT system's NonbondedForce, not out of the file.

WHY THIS IS A SEPARATE SCRIPT AND NOT A CHECK ON THE PDB. The protonation step writes residue
names, the adapter collapses them, and `prepare_ev71_system.normalize_receptor` writes them
back; tleap then chooses a template and assigns the charges. Every one of those steps could
agree about the name and still produce a system whose charge is not what was intended. A name
is a claim; the charge on the atoms is the evidence.

This is the check that caught CYS363: the project owner's note in
/home/ben/code/projects/targets/cry1/experiments/halogen_walk/results/receptor_cys_fix.json
records "total charge +4.0, read back out of the built System's NonbondedForce rather than
assumed from the file". The same check here would catch a histidine that was named HID and
parameterised as HIP.

WHAT IT REPORTS. The total charge of the prepared system, the total over the protein only, and
the charge of every histidine and cysteine residue summed over its own atoms, each compared
against what its residue name implies: HID and HIE 0, HIP +1, CYS 0, CYX 0, CYM -1. A residue
whose summed atomic charge differs from its name's nominal value by more than the tolerance is
reported as a disagreement and the script exits non-zero.

The tolerance is 0.01 e, which is `prepare_ev71_system.AMBER_CHARGE_ROUNDING_TOLERANCE`,
quoted so the two agree about what rounding is.
"""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path

#: Nominal formal charge implied by each residue name, for the residues this checks.
NOMINAL = {"HID": 0, "HIE": 0, "HIP": 1, "HIS": 0, "CYS": 0, "CYX": 0, "CYM": -1}

#: prepare_ev71_system.AMBER_CHARGE_ROUNDING_TOLERANCE, quoted rather than chosen again.
TOLERANCE = 1.0e-2

WATER_NAMES = {"WAT", "HOH", "TIP3", "SOL"}


def options() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prmtop", type=Path, required=True)
    parser.add_argument("--rst7", type=Path, required=True)
    parser.add_argument("--arm", required=True)
    parser.add_argument(
        "--expected-histidine-charge",
        type=int,
        required=True,
        help="Total histidine charge the protonation receipt declares. Checked, not inferred.",
    )
    parser.add_argument(
        "--assignment",
        type=Path,
        default=None,
        help=(
            "The adapter's receipt, data/h08_receptor_adapted_ph<ph>.json. WITHOUT IT THE "
            "PER-RESIDUE CHECK CANNOT BE MADE: the AMBER topology labels every histidine `HIS` "
            "whatever template tleap used, and its residue id does not carry the deposited "
            "numbering either (A7 arrives as id 16, A473 as 1472), so neither the name nor the "
            "id in the topology identifies which histidine should be charged. The receipt "
            "lists them in deposited order and the topology preserves protein order, so they "
            "are compared position by position and BOTH labels are reported."
        ),
    )
    parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args()


def main() -> int:
    opt = options()
    # Imported here so the module docstring is readable without openmm installed.
    from openmm import app, NonbondedForce, unit

    prmtop = app.AmberPrmtopFile(str(opt.prmtop))
    system = prmtop.createSystem()
    forces = [f for f in system.getForces() if isinstance(f, NonbondedForce)]
    if len(forces) != 1:
        raise SystemExit(f"Expected exactly one NonbondedForce; found {len(forces)}")
    nonbonded = forces[0]

    charges = []
    for index in range(nonbonded.getNumParticles()):
        charge, _, _ = nonbonded.getParticleParameters(index)
        charges.append(charge.value_in_unit(unit.elementary_charge))

    atoms = list(prmtop.topology.atoms())
    if len(atoms) != len(charges):
        raise SystemExit(
            f"{len(atoms)} atoms in the topology against {len(charges)} particles in the "
            "NonbondedForce; these are not the same system"
        )

    per_residue: dict[tuple, float] = defaultdict(float)
    residue_name: dict[tuple, str] = {}
    for atom, charge in zip(atoms, charges):
        residue = atom.residue
        key = (residue.chain.id, residue.id, residue.name)
        per_residue[key] += charge
        residue_name[key] = residue.name

    total = sum(charges)
    water_charge = sum(
        value for key, value in per_residue.items() if key[2].strip() in WATER_NAMES
    )
    # The protein's own charge, which is the number the project owner asked for: the solvated
    # system is neutralised by counter-ions, so its total is always about zero and says nothing
    # about the protonation. Everything that is not water, not an ion and not the ligand.
    ion_names = {"NA", "CL", "K", "MG", "ZN", "Na+", "Cl-", "NA+", "CL-"}
    protein_charge = sum(
        value
        for key, value in per_residue.items()
        if key[2].strip() not in WATER_NAMES
        and key[2].strip() not in ion_names
        and key[2].strip() != "LIG"
    )
    ligand_charge = sum(
        value for key, value in per_residue.items() if key[2].strip() == "LIG"
    )
    counterion_charge = sum(
        value for key, value in per_residue.items() if key[2].strip() in ion_names
    )
    ion_like = {
        key[2]
        for key in per_residue
        if key[2].strip() not in WATER_NAMES and len(key[2].strip()) <= 3 and key[2].strip() in
        {"NA", "CL", "K", "MG", "ZN", "Na+", "Cl-"}
    }

    # The receipt's assignment, in deposited order. The topology preserves protein order, so
    # the nth histidine here is the nth histidine there.
    expected: list[dict] = []
    if opt.assignment is not None:
        expected = json.loads(opt.assignment.read_text())["histidines"]

    # Topology order, which is protein order. NOT sorted by the topology's residue id: that id
    # does not carry the deposited numbering and sorting on it would reorder the list.
    ordered_keys = list(per_residue)

    checked = []
    disagreements = []
    histidine_charge = 0.0
    histidine_position = 0
    for key in ordered_keys:
        name = residue_name[key].strip()
        if name not in NOMINAL:
            continue
        measured = per_residue[key]
        is_histidine = name in {"HID", "HIE", "HIP", "HIS"}

        if is_histidine and expected:
            # Identify the residue and its intended charge from the receipt, not from the
            # topology, because the topology calls every one of them HIS.
            if histidine_position >= len(expected):
                raise SystemExit(
                    f"The topology holds more histidines than the receipt's {len(expected)}; "
                    "the two describe different structures."
                )
            declared = expected[histidine_position]
            nominal = declared["charge"]
            label = f"{declared['residue']} (topology id {key[1]})"
            template = declared["inferred_by_downstream_audit"]
            histidine_position += 1
        else:
            nominal = NOMINAL[name]
            label = f"{key[0]}{key[1]}"
            template = name

        entry = {
            "residue": label,
            "name_in_topology": name,
            "intended_template": template,
            "nominal_charge": nominal,
            "measured_charge": round(measured, 6),
            "agrees": abs(measured - nominal) <= TOLERANCE,
        }
        checked.append(entry)
        if is_histidine:
            histidine_charge += measured
        if not entry["agrees"]:
            disagreements.append(entry)

    if expected and histidine_position != len(expected):
        raise SystemExit(
            f"The topology holds {histidine_position} histidines against the receipt's "
            f"{len(expected)}; the two describe different structures."
        )

    histidine_charge_rounded = round(histidine_charge)
    histidine_matches_receipt = histidine_charge_rounded == opt.expected_histidine_charge

    report = {
        "arm": opt.arm,
        "prmtop": str(opt.prmtop.resolve()),
        "n_atoms": len(atoms),
        "total_charge": round(total, 6),
        "total_charge_rounded": round(total),
        "protein_charge": round(protein_charge, 6),
        "protein_charge_rounded": round(protein_charge),
        "ligand_charge": round(ligand_charge, 6),
        "counterion_charge": round(counterion_charge, 6),
        "water_charge": round(water_charge, 6),
        "charge_note": (
            "total_charge is about zero by construction: tleap neutralises the solvated system "
            "with counter-ions, so it says nothing about the protonation. protein_charge is "
            "the number that does, and ligand_charge should be the -1 declared in the SDF."
        ),
        "ion_residue_names_present": sorted(ion_like),
        "tolerance_e": TOLERANCE,
        "tolerance_source": "prepare_ev71_system.AMBER_CHARGE_ROUNDING_TOLERANCE",
        "n_residues_checked": len(checked),
        "residues": checked,
        "histidine_charge_measured": round(histidine_charge, 6),
        "histidine_charge_rounded": histidine_charge_rounded,
        "histidine_charge_expected_from_receipt": opt.expected_histidine_charge,
        "histidine_charge_matches_receipt": histidine_matches_receipt,
        "disagreements": disagreements,
        "accepted": not disagreements and histidine_matches_receipt,
        "method": (
            "Charges are read per particle from the built System's NonbondedForce and summed "
            "per residue from the topology, never taken from the PDB or the receipt. A residue "
            "name is a claim; this is the evidence."
        ),
    }
    opt.report.parent.mkdir(parents=True, exist_ok=True)
    opt.report.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k != "residues"}, indent=2,
                     sort_keys=True))
    for entry in checked:
        print(f"  {entry['residue']:<26} intended {entry['intended_template']:<4} "
              f"nominal {entry['nominal_charge']:+d} "
              f"measured {entry['measured_charge']:+.4f} "
              f"{'ok' if entry['agrees'] else 'DISAGREES'}")
    return 0 if report["accepted"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
