"""Assemble the Rowan 32 so the miel scorer can run on it unmodified.

WHY ASSEMBLY RATHER THAN A NEW SCORER. `pla15_crosscheck/score_pla15.py` already
computes E_int = E(complex) - E(receptor) - E(ligand) as a single point, which is
exactly the quantity miel computes, and it already takes `--waters`. Writing a
second scorer would make any difference between this cohort and PLA15 a
difference of code. So this only rearranges files into the shapes that script
expects: a directory of receptors named `<system>.pdb`, one multi-record SDF
whose titles are the system names, and a charges table.

THE ENDPOINT IS AFFINITY, NOT A QM ENERGY. PLA15 carries a dry QM interaction
energy and nothing else, so adding water there changes the predicted quantity
and the benchmark cannot reward it. These 32 carry experimental pK_D from 5.03
to 7.94, which is a physical observable water can legitimately improve agreement
with. That is the whole reason this cohort exists for the A/B.

ONE RECEPTOR PER LIGAND. Each of the 32 is a separate crystal structure of the
same protein with a different fragment bound, so the cohort is 32 compounds and
ONE target. It resolves a within-target ranking and nothing about breadth.
"""

from __future__ import annotations

import argparse
import csv
import pathlib
import sys


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--names", required=True, help="one ligand name a line")
    parser.add_argument("--out", required=True)
    parser.add_argument("--report", required=True)
    args = parser.parse_args()

    out = pathlib.Path(args.out)
    (out / "receptors").mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(args.cohort)))
    names = [l.strip() for l in open(args.names) if l.strip()]

    ligands, charges, labels, quarantine = [], [], [], []
    for name in names:
        row = next((r for r in rows if name in r["compound_group"]), None)
        if row is None:
            quarantine.append(f"{name}: no row in the cohort table")
            continue
        receptor, ligand = pathlib.Path(row["receptor_pdb"]), pathlib.Path(row["ligand_sdf"])
        if not receptor.exists() or not ligand.exists():
            quarantine.append(f"{name}: {'receptor' if not receptor.exists() else 'ligand'} "
                              f"file absent")
            continue
        system = row["receptor"]
        (out / "receptors" / f"{system}.pdb").write_text(receptor.read_text())

        # The scorer keys the SDF on the record title, so the title is rewritten
        # to the system name. The coordinates are untouched: these two files are
        # already in one frame, which was checked by superposing them and getting
        # a displacement of 0.000 A.
        block = ligand.read_text().split("$$$$")[0].lstrip("\n").splitlines()
        block[0] = system
        ligands.append("\n".join(block).rstrip() + "\n$$$$\n")

        # A71EV2A fragments are neutral as prepared and MACE-OFF takes no charge
        # in any case; the column exists because the scorer reads it.
        charges.append({"system": system, "charge_receptor": 0,
                        "charge_ligand": 0, "charge_complex": 0})
        labels.append({"system": system, "ligand": name, "pkd": row["pkd"],
                       "n_heavy": row["n_heavy"],
                       "butina_cluster": row["butina_cluster"]})

    (out / "ligands.sdf").write_text("".join(ligands))
    for filename, table in (("charges.csv", charges), ("labels.csv", labels)):
        if table:
            with (out / filename).open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(table[0]))
                writer.writeheader()
                writer.writerows(table)

    lines = [f"{len(labels)} systems assembled of {len(names)} requested, "
             f"{len(quarantine)} quarantined"]
    lines += [f"  QUARANTINED {q}" for q in quarantine]
    if labels:
        pkd = [float(r["pkd"]) for r in labels]
        heavy = [int(r["n_heavy"]) for r in labels]
        lines.append(f"  pK_D {min(pkd):.2f} to {max(pkd):.2f}; heavy atoms "
                     f"{min(heavy)} to {max(heavy)}; "
                     f"{len({r['butina_cluster'] for r in labels})} Butina clusters")
    pathlib.Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(args.report).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
