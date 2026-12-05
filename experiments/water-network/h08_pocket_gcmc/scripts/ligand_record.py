#!/usr/bin/env python
"""What the H08 SDF says about itself, so the charge the preparation needs is a decision and not a guess.

    python ligand_record.py --ligand <lig.sdf> --report data/h08_ligand_record.json

`prepare_ev71_system.py` refuses an SDF that does not carry `charge` and `multiplicity`
properties, which is the right refusal: a ligand's net charge is a chemistry decision and a
wrong one does not fail, it parameterises a different molecule and reports success. The H08 SDF
carries neither property; it carries only a `pdb_header`.

This rule reports what the file itself implies, with every number carrying how it was obtained,
so that whoever decides the charge is deciding between stated alternatives rather than
supplying a number from memory. IT DOES NOT CHOOSE. Nothing downstream reads its output
automatically.

The formal charge RDKit computes is the sum of the per-atom formal charges implied by the
connectivity and the explicit hydrogens AS DRAWN IN THE FILE. It is not a prediction of the
protonation state at pH 7: a carboxylic acid drawn neutral reports 0 and is charged in water,
and an amine drawn neutral reports 0 and is usually protonated. The file was written by
OpenBabel from an OpenMM-prepared structure, so its hydrogens are whatever that pipeline left,
which is why this is reported and not trusted.
"""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ligand", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    opt = parse_args()
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors

    supplier = Chem.SDMolSupplier(str(opt.ligand), removeHs=False, sanitize=True)
    molecules = [molecule for molecule in supplier if molecule is not None]
    if len(molecules) != 1:
        raise SystemExit(
            f"{opt.ligand} holds {len(molecules)} readable records; the preparation takes a "
            "single-record SDF and which record to use is not this script's decision."
        )
    molecule = molecules[0]

    charged_atoms = [
        {
            "index": atom.GetIdx(),
            "element": atom.GetSymbol(),
            "formal_charge": atom.GetFormalCharge(),
            "neighbours": [neighbour.GetSymbol() for neighbour in atom.GetNeighbors()],
        }
        for atom in molecule.GetAtoms()
        if atom.GetFormalCharge() != 0
    ]
    elements = Counter(atom.GetSymbol() for atom in molecule.GetAtoms())
    radical_electrons = sum(atom.GetNumRadicalElectrons() for atom in molecule.GetAtoms())

    opt.report.write_text(
        json.dumps(
            {
                "source": str(opt.ligand.resolve()),
                "name": molecule.GetProp("_Name") if molecule.HasProp("_Name") else None,
                "sdf_properties_present": sorted(molecule.GetPropNames()),
                "formula": rdMolDescriptors.CalcMolFormula(molecule),
                "element_counts": dict(sorted(elements.items())),
                "n_atoms": molecule.GetNumAtoms(),
                "n_heavy_atoms": molecule.GetNumHeavyAtoms(),
                "smiles": Chem.MolToSmiles(molecule),
                "formal_charge_as_drawn": Chem.GetFormalCharge(molecule),
                "charged_atoms": charged_atoms,
                "radical_electrons": radical_electrons,
                "implied_multiplicity": radical_electrons + 1,
                "exact_mass": Descriptors.ExactMolWt(molecule),
                "decision_note": (
                    "`charge` and `multiplicity` are REQUIRED by prepare_ev71_system.py and are "
                    "absent from this SDF. `formal_charge_as_drawn` is the sum of the formal "
                    "charges implied by the connectivity and the explicit hydrogens IN THE "
                    "FILE. It is not a prediction of the protonation state at pH 7 and it is "
                    "not a recommendation. The net charge and tautomer to simulate are the "
                    "project owner's decision, passed to the preparation as --ligand-charge."
                ),
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
