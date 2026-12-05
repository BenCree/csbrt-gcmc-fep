"""The 15 PLA15 proteins, as whole structures GCMC can be run in.

WHY THE PLA15 FILES THEMSELVES CANNOT BE USED. They are truncated active-site
models of 325 to 584 atoms over 26 to 52 residues, and 90 of 10GS's 325 atoms
are `bbn` truncation caps. Grand canonical water in such a model would flood the
artificial surfaces and the chemical potential would be set by the caps, so the
15 original RCSB entries are used instead and PLA15's own files supply only one
thing: which residue is the ligand.

IDENTIFYING THE LIGAND, WHICH IS NOT GUESSABLE FROM THE NAME. PLA15 renames the
ligand `unk`, and several of these entries carry more than one heterogen: 2XB8
has SO4, TRS and XNW, 3NOX has 6A5, GOL and NAG. The ligand is therefore found
GEOMETRICALLY, as the heterogen whose centroid is nearest PLA15's `unk` atoms in
the same deposited frame, and the distance is written out so a bad match is
visible rather than assumed.

THREE THINGS ARE REMOVED, AND EACH IS RECORDED.
  heterogens  buffer and cryoprotectant (MES, TRS, GOL, EDO, ACT, SO4) and
              cofactors alike, because amber14 has no template for any of them.
              2OBF's SAH and 3NOX's NAG are NOT additives and their removal is a
              real change to the pocket, so both are named in the output rather
              than folded into a count.
  terminal tails  residues unresolved at a chain end. They are absent from the
              crystal, so building them would put atoms in space the experiment
              never saw. They are dropped, not modelled.
  waters      removed from the receptor and kept separately, because they are
              the REFERENCE this experiment is measured against and must not be
              visible to the method.

NOTHING IS BUILT. An earlier version of this script modelled missing internal
residues, which put 71 built residues into 2P4Y, a quarter of a protein that was
never resolved. It does not any more: `fixer.missingResidues` is emptied before
`addMissingAtoms`, so no residue is created, and the only atoms added are the
hydrogens amber14 and the cut both require. Gaps stay gaps.

THE CUT IS MIEL'S OWN, NOT A SECOND ONE. `miel.io.truncation` performs an
SQM2.20-style cut: a residue is kept whole if ANY of its atoms lies within the
cutoff of ANY ligand atom, kept residues are written out entirely unchanged, and
a boundary residue is pruned to a BNC, BCC or BCB cap whose recipe is per
residue type, so glycine's two alpha hydrogens and proline's missing backbone H
are handled rather than assumed away. That is how the PLA15 files themselves
were made: 90 of 10GS's 325 atoms sit in `bbn` cap residues.

The module was REMOVED from miel on 2026-07-17 in commit 6d59ca7, for
architectural reasons and not scientific ones: it was the largest file in the
tree and the last path pulling the OpenFF toolkit into a run. The commit says
the receptor is "now scored exactly as supplied" and that the cap charges stay
because "a receptor truncated elsewhere and handed to miel still carries them".
This is that elsewhere. It is recovered from 6d59ca7^ and used unmodified, so
the cut here is byte-for-byte the cut miel performed.

WHAT THE CUT COSTS, STATED BECAUSE IT BEARS ON EVERY SITE FOUND. It was written
to make MOPAC and MLP single points cheap, which is a SCORING problem. Solvating
its output puts water where the protein interior used to be, and the GCMC sphere
then sits partly against formyl and methylamine caps rather than against real
protein. Hydration sites found in a truncated pocket are therefore partly a
property of the cut boundary, and that is a limitation of the input rather than
of the sampler.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys

import numpy as np

BUFFERS = {"MES", "TRS", "GOL", "EDO", "ACT", "SO4", "PO4", "DMS", "PEG", "IPA"}


def pla15_ligand_atoms(path):
    """Coordinates of PLA15's `unk` residue, which is its ligand."""
    xyz = []
    for line in pathlib.Path(path).read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[17:20].strip().upper() == "UNK":
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.asarray(xyz, float).reshape(-1, 3)


def heterogens(path):
    """Every non-water heterogen in the deposited entry, by residue."""
    groups = {}
    for line in pathlib.Path(path).read_text().splitlines():
        if not line.startswith("HETATM"):
            continue
        name = line[17:20].strip()
        if name in ("HOH", "DOD", "WAT"):
            continue
        key = (name, line[21], line[22:27].strip())
        groups.setdefault(key, []).append(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return {k: np.asarray(v, float) for k, v in groups.items()}


def deposited_waters(path):
    xyz = []
    for line in pathlib.Path(path).read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() not in ("HOH", "DOD", "WAT"):
            continue
        if not line[12:16].strip().startswith("O"):
            continue
        xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.asarray(xyz, float).reshape(-1, 3)


def _count_atoms(path):
    return sum(1 for line in pathlib.Path(path).read_text().splitlines()
               if line.startswith(("ATOM", "HETATM")))


def write_sdf(path, xyz):
    """A minimal V2000 SDF holding the ligand's atoms.

    `gcmc_apo.sdf_heavy_xyz` parses this by COLUMN rather than with RDKit,
    because the only thing it wants is a centroid. So the atom block has to sit
    at the exact offsets that reader expects: x, y, z in three ten-character
    fields and the element symbol at columns 31 to 34. Carbon is written for
    every atom because the reader's only use of the symbol is to skip hydrogen,
    and PLA15's `unk` residue carries no element column to copy.
    """
    with pathlib.Path(path).open("w") as handle:
        handle.write("pla15_ligand\n  generated\n\n")
        handle.write(f"{len(xyz):3d}  0  0  0  0  0  0  0  0  0999 V2000\n")
        for x, y, z in xyz:
            handle.write(f"{x:10.4f}{y:10.4f}{z:10.4f} C   0  0  0  0  0  0\n")
        handle.write("M  END\n$$$$\n")


def write_pdb(path, xyz, resname="HOH", element="O"):
    with pathlib.Path(path).open("w") as handle:
        for index, (x, y, z) in enumerate(xyz, start=1):
            handle.write(f"HETATM{index:5d}  {element:<3s}{resname:>4s} W"
                         f"{index:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00"
                         f"          {element:>2s}\n")
        handle.write("END\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rcsb-dir", required=True)
    parser.add_argument("--pla15-dir", required=True,
                        help="PLA15_source, read only for the `unk` residue")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--table", required=True)
    parser.add_argument("--quarantine", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--max-ligand-match", type=float, default=2.0,
                        help="centroid distance beyond which the geometric "
                             "ligand match is refused rather than accepted")
    parser.add_argument("--sphere-radius", type=float, default=8.0)
    parser.add_argument("--cutoff", type=float, default=10.0,
                        help="miel truncation cutoff in angstrom; a residue is "
                             "kept whole if any atom is within this of any "
                             "ligand atom")
    args = parser.parse_args()

    import pandas as pd
    from openmm.app import PDBFile
    from pdbfixer import PDBFixer
    from miel.io.truncation import truncate_receptor_for_target

    outdir = pathlib.Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows, quarantine, lines = [], [], []

    for source in sorted(pathlib.Path(args.rcsb_dir).glob("*.pdb")):
        code = source.stem
        target = outdir / code
        try:
            unk = pla15_ligand_atoms(pathlib.Path(args.pla15_dir) / f"{code}.pdb")
            if len(unk) == 0:
                raise ValueError("PLA15 file carries no `unk` residue")
            centre = unk.mean(axis=0)

            candidates = heterogens(source)
            if not candidates:
                raise ValueError("deposited entry carries no heterogen to match")
            best = min(candidates.items(),
                       key=lambda kv: float(np.linalg.norm(kv[1].mean(axis=0) - centre)))
            (ligand_name, chain, resid), ligand_xyz = best
            match = float(np.linalg.norm(ligand_xyz.mean(axis=0) - centre))
            if match > args.max_ligand_match:
                raise ValueError(f"nearest heterogen {ligand_name} is {match:.2f} A "
                                 f"from PLA15's ligand centroid, above "
                                 f"{args.max_ligand_match} A")

            waters = deposited_waters(source)
            near = waters[np.linalg.norm(waters - centre, axis=1) <= args.sphere_radius] \
                if len(waters) else waters

            fixer = PDBFixer(filename=str(source))
            fixer.removeHeterogens(keepWater=False)
            # NO RESIDUE IS BUILT. findMissingResidues populates the dict that
            # addMissingAtoms would build from, so it is emptied rather than
            # filtered: a gap in the deposited structure stays a gap.
            fixer.findMissingResidues()
            n_gaps = len(fixer.missingResidues)
            fixer.missingResidues = {}
            fixer.findMissingAtoms()
            fixer.addMissingAtoms()
            fixer.addMissingHydrogens(7.0)
            modelled_internal = 0

            target.mkdir(parents=True, exist_ok=True)
            write_pdb(target / "deposited_waters.pdb", near)
            write_sdf(target / "ligand.sdf", unk)
            whole = target / "receptor_whole.pdb"
            with whole.open("w") as handle:
                PDBFile.writeFile(fixer.topology, fixer.positions, handle,
                                  keepIds=True)

            # MIEL'S OWN CUT, imported and called, never reimplemented.
            receptor = target / "receptor.pdb"
            result = truncate_receptor_for_target(
                receptor_pdb_path=whole,
                ligands_sdf_path=target / "ligand.sdf",
                cutoff_angstrom=args.cutoff,
                out_path=receptor)
            n_whole = fixer.topology.getNumAtoms()
            write_pdb(target / "deposited_waters.pdb", near)

            # A distance from the pocket to the nearest MODELLED residue was
            # computed here and removed: it measured the distance to the
            # nearest atom of ANYTHING, which is always a contact distance and
            # says nothing about the built loop. `n_residues_modelled` is the
            # honest column, and 2P4Y at 71 residues is the structure to treat
            # with suspicion rather than a number that looked reassuring.

            rows.append({
                "code": code, "ligand_resname": ligand_name,
                "ligand_chain": chain, "ligand_resid": resid,
                "ligand_match_A": round(match, 3),
                "n_receptor_atoms": _count_atoms(receptor),
                "n_whole_atoms": n_whole,
                "n_gaps_left_open": n_gaps,
                "n_waters_deposited": int(len(waters)),
                "n_waters_in_sphere": int(len(near)),
                "n_residues_modelled": modelled_internal,
                "heterogens_removed": ";".join(
                    sorted({k[0] for k in candidates if k[0] != ligand_name})),
                "non_buffer_heterogens_removed": ";".join(
                    sorted({k[0] for k in candidates
                            if k[0] != ligand_name and k[0] not in BUFFERS
                            and len(k[0]) == 3})),
                "receptor_pdb": str(receptor),
                "ligand_centroid_x": centre[0], "ligand_centroid_y": centre[1],
                "ligand_centroid_z": centre[2],
            })
            lines.append(
                f"{code}: ligand {ligand_name} matched at {match:.2f} A, "
                f"{fixer.topology.getNumAtoms()} atoms, "
                f"{len(near)} deposited waters in the sphere of {len(waters)}, "
                f"{_count_atoms(receptor)} atoms after miel's cut of {n_whole}, "
                f"{n_gaps} gaps left open")
        except Exception as error:                      # noqa: BLE001
            quarantine.append((code, f"{type(error).__name__}: {error}"))
            lines.append(f"{code}: QUARANTINED {error}")

    table = pd.DataFrame(rows)
    pathlib.Path(args.table).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.table, index=False)
    with pathlib.Path(args.quarantine).open("w") as handle:
        handle.write("code,reason\n")
        for code, reason in quarantine:
            handle.write(f'"{code}","{reason}"\n')

    header = [f"{len(rows)} of {len(rows) + len(quarantine)} structures prepared"]
    if len(table):
        header.append(
            f"receptor atoms {table.n_receptor_atoms.min()} to "
            f"{table.n_receptor_atoms.max()}, deposited waters in sphere "
            f"{table.n_waters_in_sphere.min()} to {table.n_waters_in_sphere.max()}")
        header.append(
            f"ligand match worst {table.ligand_match_A.max():.2f} A; "
            f"NOTHING was modelled, {int(table.n_gaps_left_open.sum())} gaps "
            f"left open across the cohort")
        non_buffer = table[table.non_buffer_heterogens_removed != ""]
        if len(non_buffer):
            header.append("NON-BUFFER heterogens removed, which is a real change "
                          "to the pocket: " + "; ".join(
                              f"{r.code} {r.non_buffer_heterogens_removed}"
                              for r in non_buffer.itertuples()))
    text = "\n".join(header + [""] + lines)
    pathlib.Path(args.report).parent.mkdir(parents=True, exist_ok=True)
    pathlib.Path(args.report).write_text(text + "\n")
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
