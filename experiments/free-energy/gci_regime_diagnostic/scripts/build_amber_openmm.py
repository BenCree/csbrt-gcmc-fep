#!/usr/bin/env python3
"""Build solvated AMBER prmtop/rst7 inputs via OpenMM SystemGenerator + ParmEd (CPU only).

Avoids teLeap multi-chain disulfide numbering failures by building the solvated
OpenMM system with amber/ff14SB.xml, amber/tip3p_standard.xml, and
openff-2.2.0.offxml, then exporting AMBER prmtop + rst7 with ParmEd.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Sequence

import openmm
from openmm import app, unit
from openff.toolkit import Molecule
from openmmforcefields.generators import SystemGenerator
import parmed
from rdkit import Chem

STAGE_B_TARGETS = ("thrombin", "hsp90_kung", "taf12")
WATER_RESNAMES = {"HOH", "WAT", "DOD", "SOL", "SPC", "T3P", "TIP3"}


def normalize_waterset_pdb_for_openmm(src_pdb: Path, dst_pdb: Path) -> Path:
    """Fix NME methyl CA->CH3, clear insertion codes sequentially, and drop legacy numbered H."""
    lines_out: list[str] = []
    res_counter = 0
    last_res_key: tuple[str, str, str, str] | None = None
    last_chain: str | None = None
    in_solvent = False

    for raw in src_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        rec = raw[0:6].strip()
        if rec == "TER":
            lines_out.append("TER")
            last_res_key = None
            last_chain = None
            continue
        if rec == "END":
            continue
        if rec not in ("ATOM", "HETATM"):
            continue

        atom_name = raw[12:16].strip()
        resname = raw[17:20].strip()
        chain = raw[21:22]
        resseq = raw[22:26]
        icode = raw[26:27]
        rkey = (rec, chain, resseq, icode)

        is_water = resname in WATER_RESNAMES
        if is_water and not in_solvent:
            if lines_out and lines_out[-1] != "TER":
                lines_out.append("TER")
            in_solvent = True
        elif (not is_water) and last_chain is not None and chain != last_chain:
            if lines_out and lines_out[-1] != "TER":
                lines_out.append("TER")

        if rkey != last_res_key:
            res_counter += 1
            last_res_key = rkey
        last_chain = chain

        if resname == "NME" and atom_name == "CA":
            atom_name = "C"
        elif resname == "ACE" and atom_name in ("1H", "2H", "3H"):
            atom_name = f"H{atom_name[0]}"
        elif (not is_water) and atom_name and atom_name[0].isdigit() and "H" in atom_name:
            continue

        aname_fmt = f"{atom_name:<4s}" if len(atom_name) == 4 else f" {atom_name:<3s}"
        newline = f"{raw[:12]}{aname_fmt}{raw[16:21]}{chain}{res_counter:4d} {raw[27:]}"
        lines_out.append(newline)

    lines_out.append("END")
    dst_pdb.parent.mkdir(parents=True, exist_ok=True)
    dst_pdb.write_text("\n".join(lines_out) + "\n")
    return dst_pdb


def build_one_system(
    *,
    receptor_id: str,
    protein_pdb: Path,
    ligands_sdf: Path,
    outdir: Path,
) -> dict[str, str]:
    """Build solvated AMBER prmtop/rst7 for one water_set target."""
    rec_dir = outdir / receptor_id
    rec_dir.mkdir(parents=True, exist_ok=True)

    clean_pdb = normalize_waterset_pdb_for_openmm(protein_pdb, rec_dir / "protein_openmm.pdb")

    supp = Chem.SDMolSupplier(str(ligands_sdf), removeHs=False, sanitize=True)
    rdmol = next((m for m in supp if m is not None), None)
    if rdmol is None:
        raise ValueError(f"No valid molecule in {ligands_sdf}")
    rdmol = Chem.AddHs(rdmol, addCoords=True)
    lig_sdf = rec_dir / "lig0.sdf"
    w = Chem.SDWriter(str(lig_sdf))
    w.write(rdmol)
    w.close()

    off_mol = Molecule.from_rdkit(rdmol, allow_undefined_stereo=True)
    off_mol.assign_partial_charges(partial_charge_method="openff-gnn-am1bcc-1.0.0.pt")
    lig_top = off_mol.to_topology().to_openmm()
    for res in lig_top.residues():
        res.name = "LIG"
    lig_pos_nm = off_mol.conformers[0].m_as("nanometer") * unit.nanometer

    pdb = app.PDBFile(str(clean_pdb))
    modeller = app.Modeller(pdb.topology, pdb.positions)
    modeller.add(lig_top, lig_pos_nm)

    # Remove hydrogens on ACE/NME/residues if needed and rebuild missing standard hydrogens
    sg = SystemGenerator(
        forcefields=["amber/ff14SB.xml", "amber/tip3p_standard.xml"],
        small_molecule_forcefield="openff-2.2.0.offxml",
        molecules=[off_mol],
        forcefield_kwargs={"constraints": None, "rigidWater": False},
        periodic_forcefield_kwargs={
            "nonbondedMethod": app.PME,
            "nonbondedCutoff": 1.2 * unit.nanometer,
        },
    )
    modeller.addHydrogens(sg.forcefield)
    modeller.addSolvent(
        sg.forcefield,
        model="tip3p",
        padding=1.0 * unit.nanometer,
        ionicStrength=0.15 * unit.molar,
    )
    for res in modeller.topology.residues():
        if res.name == "HOH":
            res.name = "WAT"

    system = sg.create_system(modeller.topology)
    pmd_struct = parmed.openmm.load_topology(
        modeller.topology, system, xyz=modeller.positions
    )
    prmtop_path = rec_dir / f"{receptor_id}_solv.prmtop"
    rst7_path = rec_dir / f"{receptor_id}_solv.rst7"
    pmd_struct.save(str(prmtop_path), overwrite=True)
    pmd_struct.save(str(rst7_path), format="rst7", overwrite=True)

    return {
        "receptor_id": receptor_id,
        "prmtop": str(prmtop_path),
        "rst7": str(rst7_path),
        "n_atoms": int(len(pmd_struct.atoms)),
        "n_waters": int(sum(1 for r in pmd_struct.residues if r.name == "WAT")),
    }


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--waterset-dir", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--targets", nargs="+", default=list(STAGE_B_TARGETS))
    args = ap.parse_args(argv)

    summary = {}
    for rec in args.targets:
        info = build_one_system(
            receptor_id=rec,
            protein_pdb=args.waterset_dir / rec / "protein.pdb",
            ligands_sdf=args.waterset_dir / rec / "ligands.sdf",
            outdir=args.outdir,
        )
        summary[rec] = info
        print(f"Built {rec}: {info['n_atoms']} atoms, {info['n_waters']} WAT", flush=True)
    (args.outdir / "openmm_build_summary.json").write_text(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
