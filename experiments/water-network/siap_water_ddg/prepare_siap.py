"""Prepare ONE SiaP structure into the arrays the scorers read.

THE EXPERIMENT. Darby et al., JACS 141(40):15818-15826 (2019), doi
10.1021/jacs.9b06275, measured by ITC that an alanine-to-asparagine mutation at
SiaP residue 11, which makes NO contact with the ligand, costs 1400-fold in Kd:
0.030 uM to 42 uM, ddH +12.4 and -TddS -8.0 kcal/mol at 298 K, an observed loss
of 4.4 kcal/mol. Protein and ligand positions are unchanged to RMSD < 0.1 A. The
effect is attributed to the expulsion of a single water. A molecular mechanics
interaction energy WITHOUT water scores the same change at about 1 kcal/mol, and
its sign depends on how the asparagine amide is oriented.

So this is a known-answer test with a stated margin of roughly 3.4 kcal/mol, and
the water-blind arm is expected to fail in a documented way rather than merely
to do worse.

WHAT IS COMPUTED, per structure:
  * `ligand_protein`, one row: E(pocket+ligand) - E(pocket) - E(ligand), with
    every water removed. This is the water-blind arm.
  * one row per pocket water w: E(pocket+ligand+w) - E(pocket+ligand) - E(w),
    the water's interaction with the rest of the complex.
Each row carries the water's distance to the ligand and to residue 11, so the
water the mutation expels can be identified geometrically rather than by trusting
a label from the paper.

PREPARATION. Crystal structures carry no hydrogens and MLPs need them. The
protein and waters are protonated with PDBFixer at pH 7; the ligand is protonated
by RDKit against the RCSB ideal SDF for its component code, so bond orders come
from the chemical component dictionary rather than from PDB geometry. The ligand
is IDENTICAL between the two members of every pair, so residual ligand
protonation error largely cancels in the paired difference, and that is stated
rather than assumed.
"""
from __future__ import annotations

import argparse, csv, io, json, shutil, subprocess, sys, tempfile, time
from pathlib import Path

import numpy as np

SKIP = {"HOH", "CL", "CS", "SCN", "NA", "GOL", "EDO", "SO4", "PO4", "ACT", "MG", "ZN", "CA"}
EV_TO_KCAL = 23.060541945329334


def split_pdb(path, ligand_code):
    """Return (protein_and_water_pdb_text, ligand_pdb_text). Altloc A or blank only."""
    prot, lig = [], []
    for line in Path(path).read_text().splitlines():
        rec = line[:6]
        # Only atom records are carried through. Passing the original TER lines
        # produced empty residues that made pdb2pqr fail with an IndexError deep
        # in its own residue constructor, naming nothing.
        if rec not in ("ATOM  ", "HETATM"):
            continue
        if line[16] not in (" ", "A"):          # one altloc only, stated
            continue
        resn = line[17:20].strip()
        if resn == ligand_code:
            lig.append(line)
        elif rec == "ATOM  " or resn == "HOH":
            prot.append(line)
    # Drop any polymer residue missing a backbone atom. 2XA5 carries HIS A 310
    # with no N, CA, C or O, and pdb2pqr raises a bare RuntimeError on it that
    # names nothing. An incomplete residue is quarantined with its reason rather
    # than being allowed to fail the whole structure, and the caller reports it.
    from collections import defaultdict
    atoms = defaultdict(set); byres = defaultdict(list)
    for l in prot:
        if l[:6] == "ATOM  ":
            k = (l[21], l[22:27])
            atoms[k].add(l[12:16].strip()); byres[k].append(l)
    dropped = [k for k, names in atoms.items() if not {"N", "CA", "C"} <= names]
    keep, gone = [], {f"{k[0]}:{k[1].strip()}" for k in dropped}
    for l in prot:
        if l[:6] == "ATOM  " and (l[21], l[22:27]) in dropped:
            continue
        keep.append(l)
    return ("\n".join(keep) + "\nEND\n", "\n".join(lig) + "\nEND\n", sorted(gone))


def protonate_pdb2pqr(pdb_text, exe, ph):
    """PDB2PQR with PROPKA titration states, which PDBFixer does not do.

    PDBFixer's addMissingHydrogens applies simple rules and runs NO pKa
    calculation and picks NO histidine tautomer. For a hydrogen-bond network
    question the tautomer and the Asp/Glu/His states decide which donors and
    acceptors exist, so the two routes can give different networks from the same
    crystal. This is the route `csbrt-gcmc-fep/protein_prep` uses; both are
    offered here so the difference is measured rather than assumed.
    """
    with tempfile.TemporaryDirectory() as td:
        src, out = Path(td) / "in.pdb", Path(td) / "out.pdb"
        src.write_text(pdb_text)
        cmd = [exe, "--ff=AMBER", f"--with-ph={ph}", "--titration-state-method=propka",
               "--keep-chain", "--pdb-output", str(out), str(src), str(Path(td) / "out.pqr")]
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        if not out.exists():
            raise RuntimeError(f"pdb2pqr wrote no output: {r.stderr[-400:]}")
        return out.read_text()


def protonate_protein(pdb_text):
    from pdbfixer import PDBFixer
    from openmm.app import PDBFile
    fixer = PDBFixer(pdbfile=io.StringIO(pdb_text))
    fixer.findMissingResidues()
    fixer.missingResidues = {}                  # never build unresolved loops
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.0)
    out = io.StringIO()
    PDBFile.writeFile(fixer.topology, fixer.positions, out, keepIds=True)
    return out.getvalue()


def protonate_ligand(lig_text, template_sdf):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    mol = Chem.MolFromPDBBlock(lig_text, removeHs=False, sanitize=False)
    if mol is None:
        raise ValueError("RDKit could not read the ligand block")
    template = Chem.MolFromMolFile(str(template_sdf), removeHs=True)
    if template is None:
        raise ValueError(f"could not read the ideal SDF at {template_sdf}")
    mol = AllChem.AssignBondOrdersFromTemplate(template, mol)
    mol = Chem.AddHs(mol, addCoords=True)
    conf = mol.GetConformer()
    z = np.array([a.GetAtomicNum() for a in mol.GetAtoms()], int)
    x = np.array([list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())], float)
    return z, x, Chem.GetFormalCharge(mol)


def parse_protonated(pdb_text):
    """Elements, coords, residue key and record kind for a protonated PDB."""
    import re
    Z = {s: i for i, s in enumerate(
        "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
        "Cu Zn".split())}
    z, x, key, kind = [], [], [], []
    for l in pdb_text.splitlines():
        if l[:6] not in ("ATOM  ", "HETATM"):
            continue
        el = (l[76:78].strip() or re.sub(r"[^A-Za-z]", "", l[12:16].strip())[:1]).capitalize()
        if el not in Z:
            continue
        z.append(Z[el]); x.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        resn, chain, resi = l[17:20].strip(), l[21], l[22:26].strip()
        key.append(f"{chain}:{resn}:{resi}")
        kind.append("water" if resn == "HOH" else "protein")
    return np.array(z, int), np.array(x, float), np.array(key), np.array(kind)



def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--ligand-code", required=True)
    ap.add_argument("--ligand-template", required=True)
    ap.add_argument("--pocket-cutoff", type=float, default=6.0)
    ap.add_argument("--water-cutoff", type=float, default=6.0)
    ap.add_argument("--mutation-resi", type=int, default=11)
    ap.add_argument("--protonation", default="pdbfixer",
                    choices=["pdbfixer", "pdb2pqr"],
                    help="pdbfixer applies simple rules; pdb2pqr runs PROPKA and "
                         "assigns histidine tautomers. They can differ.")
    ap.add_argument("--pdb2pqr", default="/home/ben/miniforge3/envs/protonate/bin/pdb2pqr30")
    ap.add_argument("--ph", type=float, default=7.0)
    ap.add_argument("--out", required=True); ap.add_argument("--report")
    a = ap.parse_args()

    lines = []
    def say(s):
        print(s, flush=True); lines.append(s)

    code = Path(a.pdb).stem
    prot_text, lig_text, dropped = split_pdb(a.pdb, a.ligand_code)
    if dropped:
        say(f"  QUARANTINED {len(dropped)} incomplete residue(s), missing a "
            f"backbone atom: {', '.join(dropped)}")
    lz, lx, lq = protonate_ligand(lig_text, a.ligand_template)
    if a.protonation == "pdb2pqr":
        prot_h = protonate_pdb2pqr(prot_text, a.pdb2pqr, a.ph)
    else:
        prot_h = protonate_protein(prot_text)
    pz, px, pkey, pkind = parse_protonated(prot_h)
    say(f"protonation route: {a.protonation}")
    say(f"{code}: ligand {a.ligand_code} {len(lz)} atoms charge {lq:+d}; "
        f"protonated protein+water {len(pz)} atoms")

    d = np.linalg.norm(px[:, None, :] - lx[None, :, :], axis=2).min(axis=1)
    near = set(pkey[d <= a.pocket_cutoff])
    prot_mask = np.array([(k in near) and (t == "protein") for k, t in zip(pkey, pkind)])
    water_keys = sorted({k for k, t, dd in zip(pkey, pkind, d)
                         if t == "water" and dd <= a.water_cutoff})
    m11 = np.array([k.split(":")[2] == str(a.mutation_resi) and t == "protein"
                    for k, t in zip(pkey, pkind)])
    res11 = pkey[m11][0].split(":")[1] if m11.any() else "?"
    say(f"  pocket {int(prot_mask.sum())} protein atoms, {len(water_keys)} waters, "
        f"residue {a.mutation_resi} is {res11}")

    np.savez_compressed(
        a.out, code=code, ligand_code=a.ligand_code, res11=res11,
        lig_z=lz, lig_x=lx, lig_q=lq,
        pocket_z=pz[prot_mask], pocket_x=px[prot_mask],
        water_keys=np.array(water_keys),
        water_z=np.array([pz[pkey == k] for k in water_keys], dtype=object),
        water_x=np.array([px[pkey == k] for k in water_keys], dtype=object),
        res11_x=px[m11] if m11.any() else np.zeros((0, 3)),
        allow_pickle=True)
    say(f"wrote {a.out}")
    if a.report:
        Path(a.report).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
