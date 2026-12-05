#!/usr/bin/env python3
"""Conform a PDB2PQR/PROPKA receptor to what the checked-out Loch preparation audits.

THERE ARE TWO GENERATIONS OF THIS CONTRACT AND THEY DISAGREE. That disagreement is the reason
this file exists and it is not smoothed over.

`moshe/references/porting.md` lines 39 to 62 describe an audit that ACCEPTS the AMBER
protonation variants: "standard/AMBER residue names | PROPKA emits HID/HIE/HIP/CYX/CYM/ASH/
GLH/LYN | accept them: ff14SB parameterises all of these", and "histidine templates recorded ==
audit's inference | preparation only scanned residues named HIS, skipping HID/HIE/HIP | scan
the whole HIS/HID/HIE/HIP set so both sides agree".

The `prepare_ev71_system.py` actually checked out in `loch_fep_pipeline/scripts`, which is the
one the EV-A71 arm ran and the one this experiment runs, is the EARLIER generation. Its
`STANDARD_AMINO_ACIDS` holds the plain twenty, `HIS` among them and no `HID`, `HIE`, `HIP` or
`CYX`, so it REFUSES a PROPKA-named receptor outright; and `normalize_receptor` derives each
histidine's template itself from whether `HD1` and `HE2` are present, renaming `HIS` to `HID`,
`HIE` or `HIP` on the way through. The pH-dependent assignment therefore has to reach it in
the HYDROGENS, not in the residue names.

porting.md says what to do before collapsing a name, and this script does exactly that and
refuses to proceed otherwise:

    "Before accepting the second, re-derive each template from HD1/HE2 occupancy and confirm
     it reproduces the supplied names exactly."

So: every histidine's name as PROPKA assigned it is compared against the name the downstream
audit will infer from that residue's own HD1 and HE2 atoms. If a single one disagrees the
script fails and names it, because a mismatch means collapsing the name WOULD lose the
assignment, which is the thing porting.md warns against. Only when all of them agree is the
name written back to `HIS`, and the per-residue assignment is recorded in the receipt so it
travels with every water number this receptor produces.

ANY OTHER AMBER VARIANT IS REPORTED, NEVER COLLAPSED. `CYX` is a disulfide and `CYM`, `ASH`,
`GLH` and `LYN` are charge states; silently writing any of them back to its parent name would
change the chemistry with nothing to re-derive it from, unlike histidine where the hydrogens
carry it. If one appears the script stops and says so: that is a decision for the project
owner, not an adapter's to take.

THE N-TERMINAL HYDROGEN is renamed `H1` -> `H` because the downstream audit requires exactly
one backbone `H` on the first residue and renames it to `H1` itself; `--ffout=AMBER` has
already done that renaming. The round trip is exact and the count is asserted both ways.

NOTHING IS MOVED. No coordinate is touched and no atom is added or removed.
"""

from __future__ import annotations

import argparse
import json
from collections import defaultdict
from pathlib import Path

#: What PROPKA may emit, and how each maps back. Only histidine is collapsible, because only
#: histidine's state is recoverable from the hydrogens the downstream audit reads.
HISTIDINE_VARIANTS = {"HID", "HIE", "HIP"}
UNCOLLAPSIBLE_VARIANTS = {
    "CYX": "a disulfide bond; collapsing it to CYS would break the bond",
    "CYM": "a deprotonated cysteine, charge -1",
    "ASH": "a protonated aspartate, neutral where ASP is -1",
    "GLH": "a protonated glutamate, neutral where GLU is -1",
    "LYN": "a neutral lysine where LYS is +1",
}

#: The template the downstream audit infers, keyed by (HD1 present, HE2 present). This is a
#: transcription of prepare_ev71_system.normalize_receptor and must stay one.
INFERRED = {(True, True): "HIP", (True, False): "HID", (False, True): "HIE"}


def options() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protonated", type=Path, required=True, help="PDB2PQR --pdb-output")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--ph", type=float, required=True, help="Recorded in the receipt")
    parser.add_argument("--tool", required=True, help="Recorded in the receipt, with version")
    return parser.parse_args()


def main() -> None:
    opt = options()
    lines = opt.protonated.read_text().splitlines(keepends=True)

    residue_atoms: dict[tuple, set[str]] = defaultdict(set)
    residue_name: dict[tuple, str] = {}
    order: list[tuple] = []
    for line in lines:
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        key = (line[21], line[22:26], line[26])
        if key not in residue_atoms:
            order.append(key)
            residue_name[key] = line[17:20].strip()
        residue_atoms[key].add(line[12:16].strip())

    blocking = []
    for key in order:
        name = residue_name[key]
        if name in UNCOLLAPSIBLE_VARIANTS:
            blocking.append(
                {
                    "residue": f"{key[0]}{key[1].strip()}{key[2].strip()}",
                    "name": name,
                    "why": UNCOLLAPSIBLE_VARIANTS[name],
                }
            )
    if blocking:
        raise SystemExit(
            "PROPKA assigned AMBER variants this adapter will not collapse, because unlike "
            "histidine their state is not recoverable from the hydrogens the downstream audit "
            "reads. The checked-out prepare_ev71_system.py refuses them and the right fix is "
            "the project owner's:\n"
            + json.dumps(blocking, indent=2)
        )

    histidines = []
    disagreements = []
    for key in order:
        name = residue_name[key]
        if name not in HISTIDINE_VARIANTS and name != "HIS":
            continue
        atoms = residue_atoms[key]
        inferred = INFERRED.get(("HD1" in atoms, "HE2" in atoms))
        label = f"{key[0]}{key[1].strip()}{key[2].strip()}"
        histidines.append(
            {
                "residue": label,
                "propka_name": name,
                "has_hd1": "HD1" in atoms,
                "has_he2": "HE2" in atoms,
                "inferred_by_downstream_audit": inferred,
                "agrees": inferred == name,
                "charge": 1 if inferred == "HIP" else 0,
            }
        )
        if inferred != name:
            disagreements.append(histidines[-1])

    if disagreements:
        raise SystemExit(
            "The template the downstream audit infers from HD1/HE2 does not reproduce the name "
            "PROPKA assigned, so collapsing the name WOULD discard the pH-dependent "
            "assignment, which is exactly what porting.md lines 56 to 62 warn against. "
            "Refusing:\n" + json.dumps(disagreements, indent=2)
        )
    if not histidines:
        raise SystemExit("No histidine found in the protonated receptor; nothing to verify")

    first = order[0]
    renamed_back = 0
    collapsed = 0
    out_lines = []
    for line in lines:
        if line.startswith("ATOM  "):
            key = (line[21], line[22:26], line[26])
            if residue_name[key] in HISTIDINE_VARIANTS:
                line = line[:17] + f"{'HIS':>3}" + line[20:]
                collapsed += 1
            # The downstream audit looks for exactly one backbone `H` on the first residue and
            # renames it to `H1` itself; --ffout=AMBER already produced `H1`. Hand it back the
            # form it expects and let it redo the rename, so the round trip is exact.
            if key == first and line[12:16].strip() == "H1":
                line = line[:12] + f"{'H':>4}" + line[16:]
                renamed_back += 1
        out_lines.append(line)

    if renamed_back != 1:
        raise SystemExit(
            f"Expected exactly one N-terminal H1 to hand back as H; found {renamed_back}. The "
            "downstream audit requires exactly one and will refuse this file."
        )

    opt.out.parent.mkdir(parents=True, exist_ok=True)
    opt.out.write_text("".join(out_lines))

    charged = [h for h in histidines if h["charge"]]
    report = {
        "source": str(opt.protonated.resolve()),
        "output": str(opt.out.resolve()),
        "ph": opt.ph,
        "tool": opt.tool,
        "n_histidines": len(histidines),
        "n_hip": sum(h["inferred_by_downstream_audit"] == "HIP" for h in histidines),
        "n_hid": sum(h["inferred_by_downstream_audit"] == "HID" for h in histidines),
        "n_hie": sum(h["inferred_by_downstream_audit"] == "HIE" for h in histidines),
        "histidine_charge_total": len(charged),
        "histidines": histidines,
        "atom_records_renamed_to_HIS": collapsed,
        "n_terminal_h1_handed_back_as_h": renamed_back,
        "verification": (
            "Every histidine's PROPKA name was reproduced exactly by re-deriving the template "
            "from its own HD1 and HE2 atoms, which is what porting.md lines 56 to 62 require "
            "before a name is collapsed. The residue name is therefore the only thing changed "
            "and the assignment reaches the preparation in the hydrogens, which is where the "
            "checked-out normalize_receptor reads it from. No coordinate was touched."
        ),
        "not_a_verification": (
            "This is a check on names and atom presence. It is NOT a check that the built "
            "system carries the intended charge; that is read back per residue from the "
            "OpenMM NonbondedForce by scripts/verify_system_charges.py."
        ),
    }
    opt.report.parent.mkdir(parents=True, exist_ok=True)
    opt.report.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k != "histidines"}, indent=2,
                     sort_keys=True))
    for entry in histidines:
        print(f"  {entry['residue']:>8}  {entry['inferred_by_downstream_audit']}  "
              f"charge {entry['charge']:+d}")


if __name__ == "__main__":
    main()
