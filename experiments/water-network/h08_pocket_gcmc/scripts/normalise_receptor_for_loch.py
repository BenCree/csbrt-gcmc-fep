#!/usr/bin/env python
"""Put a docking receptor into the form the Loch pipeline's preparation will accept.

    python normalise_receptor_for_loch.py --receptor <in.pdb> --waters drop|keep \
        --out <out.pdb> --report <out.json>

WHY THIS EXISTS. `prepare_ev71_system.py` refuses any receptor carrying HETATM records, in its
own words so that none is "silently discarded". recfinal_h08.pdb carries 750 HETATM records and
all of them are crystallographic water: 250 oxygens and 500 hydrogens, so 250 WATER MOLECULES.
The distinction matters because a report that says 750 waters overstates the deposited water by
a factor of three, and the number of molecules is what any comparison against GCMC output is
made on. This script counts oxygens and reports both.

Everything else about that file already satisfies the contract: one chain, 7,993 ATOM records,
one TER immediately after the final ATOM, one END, no MODEL records and no altloc characters.
That the water is the ONLY thing blocking preparation has NOT been verified end to end: the
preparation refuses the ligand SDF before it reaches the receptor normalisation, so the
remaining checks in `normalize_receptor` have never run on this file.

`--waters` HAS NO DEFAULT AND IS REQUIRED. A wrong default would not fail: it would simulate a
different system and report success. The choice is recorded in the output report, in the
command that produced it and in the run record, so which one was made is never in doubt.

WHAT THE TWO CHOICES MEAN, so that whoever makes it is choosing between known things:

  drop   The pocket starts dry and GCMC places every water. The deposited waters then become an
         independent reference the run can be scored against rather than an input it was given,
         which is the only way "did GCMC find the crystallographic waters" stays a question.
         It also removes an asymmetry: those waters were fixed by one ligand in one crystal and
         this lab has measured that a receptor's own deposited waters make rigid docking WORSE
         by 7.6 percentage points top-1 under 2 A.
  keep   The deposited waters are carried into the simulation as part of the solvent. The run
         then answers whether GCMC KEEPS the experimental water, which is a different question
         and the one `gcmc_water_retention` was built for. It biases any comparison against
         deposited water, because the answer was supplied.

Neither is the safe option and this script takes no view. CONECT records are dropped in both
cases: they index atom serial numbers that do not survive reparameterisation, and tleap rebuilds
connectivity from residue templates regardless.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

WATER_NAMES = {"HOH", "WAT", "TIP3", "SOL", "DOD"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument(
        "--waters",
        required=True,
        choices=("drop", "keep"),
        help="What to do with deposited water. REQUIRED: there is no safe default.",
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    opt = parse_args()
    lines = opt.receptor.read_text().splitlines(keepends=True)

    atoms = [line for line in lines if line.startswith("ATOM  ")]
    heteroatoms = [line for line in lines if line.startswith("HETATM")]
    water_hetatms = [line for line in heteroatoms if line[17:20].strip() in WATER_NAMES]
    other_hetatms = [line for line in heteroatoms if line[17:20].strip() not in WATER_NAMES]

    if not atoms:
        raise SystemExit(f"No ATOM records in {opt.receptor}")

    # A heteroatom that is not water is a cofactor, an ion or a ligand, and dropping one
    # silently is how a receptor loses its metal. This script refuses rather than guesses.
    if other_hetatms:
        names = sorted({line[17:20].strip() for line in other_hetatms})
        raise SystemExit(
            f"{opt.receptor} carries {len(other_hetatms)} non-water HETATM records ({names}). "
            "This script only knows what to do with water. Decide what each of these is and "
            "handle it explicitly."
        )

    if any(line.startswith(("MODEL ", "ENDMDL")) for line in lines):
        raise SystemExit("The preparation requires a single-model PDB without MODEL records")
    altlocs = {line[16] for line in atoms} - {" "}
    if altlocs:
        raise SystemExit(
            f"Alternate locations {sorted(altlocs)} are present. Which conformer to keep is a "
            "decision, so it is not made here."
        )

    kept_waters: list[str] = []
    if opt.waters == "keep":
        # Kept water is written as ATOM records under the residue name tleap's TIP3P template
        # uses, because the contract this normalisation exists to satisfy forbids HETATM.
        for line in water_hetatms:
            kept_waters.append("ATOM  " + line[6:17] + "WAT" + line[20:])

    out_lines = list(atoms)
    out_lines.append("TER\n")
    out_lines.extend(kept_waters)
    if kept_waters:
        out_lines.append("TER\n")
    out_lines.append("END\n")
    opt.out.write_text("".join(out_lines))

    opt.report.write_text(
        json.dumps(
            {
                "source": str(opt.receptor.resolve()),
                "output": str(opt.out.resolve()),
                "waters": opt.waters,
                "n_protein_atoms": len(atoms),
                "n_water_hetatm_records_in_source": len(water_hetatms),
                "n_water_molecules_in_source": sum(
                    1 for line in water_hetatms if line[76:78].strip().upper() == "O"
                ),
                "n_water_atoms_written": len(kept_waters),
                "n_conect_dropped": sum(1 for line in lines if line.startswith("CONECT")),
                "decision_note": (
                    "Whether the deposited waters are dropped or kept is the project owner's "
                    "decision and it changes the question the run answers. `drop` asks whether "
                    "GCMC finds the water; `keep` asks whether it retains it."
                ),
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
