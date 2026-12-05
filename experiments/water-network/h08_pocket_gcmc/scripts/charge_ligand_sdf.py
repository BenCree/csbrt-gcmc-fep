#!/usr/bin/env python3
"""Write the H08 ligand SDF with the `charge` and `multiplicity` metadata the Loch
preparation requires, and record what was written and on whose authority.

WHY THIS EXISTS, AND WHY `--ligand-charge` DOES NOT DO IT.
`prepare_ev71_system.py` takes `--ligand-charge` and `--ligand-multiplicity`, but it reads the
SDF first: `main()` calls `ligand_record(ligand)` at line 547, which calls
`integral_sdf_property(molecule, "charge")` at line 123, which RAISES on a missing property
before either flag is looked at. Line 548 then uses the flag only to override the value it
already read, and line 549 refuses a flag that disagrees with it. The metadata therefore has to
be in the file, and the flags can only restate it. One direct attempt failed exactly here:
`ValueError: Ligand SDF is missing required 'charge' metadata`.

WHAT IS AND IS NOT DECIDED HERE. The charge and multiplicity are passed in as arguments and are
the project owner's decision. This script takes none of its own: it writes what it is given,
and REFUSES to write a charge that disagrees with the molecular graph's own formal charge,
because `prepare_ev71_system.py` line 125 would refuse it later anyway and failing here is
cheaper and says why.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from rdkit import Chem


def options() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ligand", type=Path, required=True, help="The raw single-record SDF")
    parser.add_argument(
        "--charge",
        type=int,
        required=True,
        help="Net formal charge to simulate. THE PROJECT OWNER'S DECISION; no default.",
    )
    parser.add_argument(
        "--multiplicity",
        type=int,
        required=True,
        help="Spin multiplicity. THE PROJECT OWNER'S DECISION; no default.",
    )
    parser.add_argument(
        "--decided-by",
        required=True,
        help="Who took the charge decision and when, recorded verbatim in the report.",
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    opt = options()
    supplier = Chem.SDMolSupplier(str(opt.ligand), removeHs=False, sanitize=True)
    molecules = [molecule for molecule in supplier if molecule is not None]
    if len(molecules) != 1:
        raise ValueError(
            f"{opt.ligand} holds {len(molecules)} readable records; the preparation requires "
            "exactly one"
        )
    molecule = molecules[0]

    formal_charge = int(Chem.GetFormalCharge(molecule))
    if opt.charge != formal_charge:
        raise ValueError(
            f"--charge {opt.charge} disagrees with the molecular graph's formal charge "
            f"{formal_charge}. prepare_ev71_system.py line 125 refuses this too. Change the "
            "structure, not the metadata."
        )
    radical_electrons = sum(atom.GetNumRadicalElectrons() for atom in molecule.GetAtoms())
    if opt.multiplicity < 1:
        raise ValueError(f"Multiplicity must be positive; got {opt.multiplicity}")
    if opt.multiplicity > radical_electrons + 1 or (
        opt.multiplicity - 1 - radical_electrons
    ) % 2:
        raise ValueError(
            f"Multiplicity {opt.multiplicity} is incompatible with {radical_electrons} radical "
            "electrons; prepare_ev71_system.py line 134 refuses this too."
        )

    molecule.SetProp("charge", str(opt.charge))
    molecule.SetProp("multiplicity", str(opt.multiplicity))
    opt.out.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(opt.out))
    writer.write(molecule)
    writer.close()

    # Read the written file back with the same reader the preparation uses, so the report
    # states what a consumer gets and not what this process believes it wrote.
    written = [m for m in Chem.SDMolSupplier(str(opt.out), removeHs=False) if m is not None]
    if len(written) != 1:
        raise ValueError(f"{opt.out} did not read back as one record")
    readback = {
        "charge": written[0].GetProp("charge"),
        "multiplicity": written[0].GetProp("multiplicity"),
        "formal_charge": int(Chem.GetFormalCharge(written[0])),
        "n_atoms": written[0].GetNumAtoms(),
        "smiles": Chem.MolToSmiles(written[0]),
    }

    report = {
        "source": str(opt.ligand.resolve()),
        "output": str(opt.out.resolve()),
        "charge_written": opt.charge,
        "multiplicity_written": opt.multiplicity,
        "formal_charge_of_graph": formal_charge,
        "radical_electrons": radical_electrons,
        "decided_by": opt.decided_by,
        "readback": readback,
        "note": (
            "The charge and multiplicity are the project owner's decision, written into the "
            "SDF because prepare_ev71_system.py reads them from the file before it reads its "
            "own --ligand-charge flag. This script decides nothing and refuses a charge that "
            "disagrees with the molecular graph."
        ),
    }
    opt.report.parent.mkdir(parents=True, exist_ok=True)
    opt.report.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
